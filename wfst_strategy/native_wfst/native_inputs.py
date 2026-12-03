"""Prepare the WFST period driver's private working tree from one telescope profile."""

import csv
import json
import math
import re
import shutil
from collections import Counter
from datetime import date, datetime, timedelta
from pathlib import Path
from zoneinfo import ZoneInfo

from ..config import instant
from ..history import observing_night


def _stamp(value):
    if not isinstance(value, str) or not re.fullmatch(r"[0-9]{6}", value):
        raise ValueError(f"Expected a six-digit observing date, got {value!r}")
    return datetime.strptime(value, "%y%m%d").date()


def _grid(profile, program):
    return profile["grids"][profile["programs"][program]["grid"]]


def _group_members(root, grid):
    with (root / grid["groups"]).open(encoding="utf-8-sig", newline="") as stream:
        return {r["field_id"]: int(r["group"]) for r in csv.DictReader(stream)}


def check_layout(profile, native_groups, wf_count):
    """Ensure native group selection and the observing-log tables use identical fields."""
    root = Path(profile["_root"])
    for program in ("WF", "DH"):
        members = _group_members(root, _grid(profile, program))
        expected = {}
        for field, group in members.items():
            expected.setdefault(group, set()).add(field)
        actual = {int(group): {str(field) for field in fields}
                  for group, fields in native_groups.items() if (int(group) < wf_count) == (program == "WF")}
        if expected != actual:
            raise ValueError(f"{program}: native field membership differs from the active group table")


def _read_matrix(directory, band, groups, night, through):
    if not band or Path(band).name != band or "\\" in band:
        raise ValueError(f"Invalid WFST filter name: {band!r}")
    path = directory / f"sci_summary_{band}.csv"
    if not path.is_file():
        raise ValueError(f"Missing WFST group history {path}. Restore the local observing history before planning.")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames or reader.fieldnames[0] != "group" or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"Invalid group history header in {path}")
        # Older WFST exports disambiguated a repeated date with a numeric suffix.
        dates = {key: _stamp(re.sub(r"\.[0-9]+$", "", key)) for key in reader.fieldnames[1:]}
        dates = {key: stamp for key, stamp in dates.items() if stamp < night and stamp <= through}
        result = {}
        for row in reader:
            group = int(row["group"])
            if group not in groups:
                continue
            if group in result:
                raise ValueError(f"Duplicate group {group} in {path}")
            result[group] = {}
            for key, stamp in dates.items():
                raw = row[key]
                if raw:
                    value = float(raw)
                    if not math.isfinite(value) or value < 0:
                        raise ValueError(f"Invalid coverage in {path}, group {group}, date {key}")
                    if stamp in result[group] and value != float(result[group][stamp]):
                        raise ValueError(f"Conflicting duplicate date in {path}, group {group}, date {key}")
                    result[group][stamp] = raw
        if set(result) != groups:
            raise ValueError(f"Missing groups {sorted(groups.difference(result))} in {path}")
        return result, set(dates.values())


def _new_dh_history(profile, members, after, night):
    """Continue the migrated DH offsets with capped coverage from subsequent real logs."""
    root = Path(profile["_root"])
    sizes = Counter(members.values())
    with (root / profile["targets"]).open(encoding="utf-8-sig", newline="") as stream:
        target_group = {r["target_id"]: members[r["field_id"]] for r in csv.DictReader(stream)
                        if r["program"] == "DH"}
    zone = ZoneInfo(profile["timezone"])
    boundary = profile.get("night_boundary_hour", 12)
    counts = Counter()
    grid_version = _grid(profile, "DH")["version"]
    ledger = root / profile["exposures"]
    if not ledger.is_file():
        raise ValueError(f"Missing WFST exposure ledger {ledger}. Restore or import the nightly logs before planning.")
    with ledger.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["program"] != "DH":
                continue
            stamp = observing_night(instant(row["observed_at"]), zone, boundary)
            if not after < stamp < night or row["grid_version"] != grid_version:
                continue
            group = target_group[row["target_id"]]
            counts[group, row["band"], stamp] += 1
    return {(group, band, stamp): min(count / sizes[group], 1.0)
            for (group, band, stamp), count in counts.items()}


def _write_history(profile, night, directory):
    root = Path(profile["_root"])
    wf_grid, dh_grid = _grid(profile, "WF"), _grid(profile, "DH")
    wf_members, dh_members = _group_members(root, wf_grid), _group_members(root, dh_grid)
    wf_groups, dh_groups = set(wf_members.values()), set(dh_members.values())
    if wf_groups & dh_groups:
        raise ValueError("The WFST period driver needs disjoint numeric WF and DH group IDs")
    wf_bands = profile["programs"]["WF"]["bands"]
    dh_bands = profile["programs"]["DH"]["bands"]
    wf_history = (root / profile["exposures"]).parent / "groups" / wf_grid["group_version"]
    seed = profile["native"].get("dh_history_seed")
    through = date.min
    if seed:
        if seed["group_version"] != dh_grid["group_version"]:
            raise ValueError("DH history seed and active group map have different versions")
        through = date.fromisoformat(seed["through"])
    recent = _new_dh_history(profile, dh_members, through, night) if (night - through).days > 1 else {}
    for band in dict.fromkeys([*wf_bands, *dh_bands]):
        dates = {night - timedelta(days=1)}
        rows = {group: {} for group in wf_groups | dh_groups}
        if band in wf_bands:
            wf_rows, wf_dates = _read_matrix(wf_history, band, wf_groups, night, date.max)
            rows.update(wf_rows)
            dates.update(wf_dates)
        if seed and band in seed["bands"]:
            dh_rows, dh_dates = _read_matrix(root / seed["directory"], band, dh_groups, night, through)
            rows.update(dh_rows)
            dates.update(dh_dates)
        for (group, observed_band, stamp), fraction in recent.items():
            if observed_band == band:
                rows[group][stamp] = fraction
                dates.add(stamp)
        # The driver indexes the previous four calendar nights by name and uses column
        # distance as elapsed days. Missing archive nights carry zero recorded coverage.
        first = min(min(dates), night - timedelta(days=4))
        calendar = [night - timedelta(days=offset) for offset in range(1, (night - first).days + 1)]
        with (directory / f"sci_summary_{band}.csv").open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["group", *(day.strftime("%y%m%d") for day in calendar)])
            for group in sorted(rows):
                writer.writerow([group, *(rows[group].get(day, "") for day in calendar)])


def _last_picked(raw, limit):
    if not isinstance(raw, dict):
        raise ValueError("Expected a group-to-date rotation map")
    for group, value in raw.items():
        if not group.isascii() or not group.isdigit() or _stamp(value) > limit:
            raise ValueError(f"Invalid WFST rotation entry: {group!r} {value!r}")
    return raw


def _previous_rotation(profile, night):
    root = Path(profile["_root"])
    version = _grid(profile, "WF")["group_version"]
    candidates = []
    for path in (root / "obs").glob("[0-9][0-9][0-9][0-9][0-9][0-9]/rotation.json"):
        stamp = _stamp(path.parent.name)
        if stamp < night:
            candidates.append((stamp, path))
    seed = profile["native"].get("rotation_seed")
    if seed:
        path = root / seed
        if path.is_file():
            snapshot = json.loads(path.read_text(encoding="utf-8"))
            stamp = date.fromisoformat(snapshot["night"])
            if stamp < night:
                candidates.append((stamp, path))
    for stamp, path in sorted(candidates, key=lambda pair: pair[0], reverse=True):
        snapshot = json.loads(path.read_text(encoding="utf-8"))
        if snapshot["group_version"] == version:
            if date.fromisoformat(snapshot["night"]) != stamp:
                raise ValueError(f"Rotation date disagrees with its night directory: {path}")
            return _last_picked(snapshot["last_picked"], stamp)
    if seed and not (root / seed).is_file():
        raise ValueError(f"Missing WFST rotation seed {root / seed}. Restore the seed or explicitly configure a fresh rotation.")
    return {}


def prepare_inputs(profile, night, scratch_data):
    """Populate a new or empty run directory. All profile inputs remain read-only."""
    root = Path(profile["_root"])
    scratch = Path(scratch_data)
    scratch.mkdir(parents=True, exist_ok=True)
    if any(scratch.iterdir()):
        raise ValueError(f"WFST working directory must be empty: {scratch}")
    native = profile["native"]
    for program in ("WF", "DH"):
        if native["group_versions"][program] != _grid(profile, program)["group_version"]:
            raise ValueError(f"Native {program} geometry must match the active group version")
    for name, source in native["geometry"].items():
        if not name or Path(name).name != name or name in {".", ".."} or "\\" in name:
            raise ValueError(f"Invalid native input name: {name!r}")
        shutil.copyfile(root / source, scratch / name)
    history = scratch / "sci_list"
    history.mkdir()
    _write_history(profile, night, history)
    for child in ("dailyupdate", "dailyimage", "obs_seq_npy", "log"):
        (scratch / "auto" / child).mkdir(parents=True)
    state = _previous_rotation(profile, night)
    (scratch / "auto" / "single_band_state.json").write_text(json.dumps(state) + "\n", encoding="utf-8")


def rotation_snapshot(profile, night, scratch_data):
    """Return the state to publish atomically alongside this night's approved periods."""
    path = Path(scratch_data) / "auto" / "single_band_state.json"
    state = _last_picked(json.loads(path.read_text(encoding="utf-8")), night)
    return {"night": night.isoformat(), "group_version": _grid(profile, "WF")["group_version"],
            "last_picked": state}
