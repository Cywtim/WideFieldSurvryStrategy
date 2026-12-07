"""Read a published period schedule and export a separate boundary-planning trial."""

import csv
from datetime import timedelta
from pathlib import Path
import math
from tempfile import TemporaryDirectory
from zoneinfo import ZoneInfo
import json
import re

import astropy.units as u
from astropy.coordinates import AltAz, SkyCoord
from astropy.time import Time
from astropy.utils import iers

from . import config
from .history import observing_night
from .location import earth_location
from .plot_daily_plan import render_daily_plan
from .pointing_atlas import write_pointing_atlas
from .plot_native_night import native_pointing, native_program, native_program_names
from .publish_periods import COLUMNS, _iso, _read_csv, _utc_from_jd, native_exposure_matches


def _period_kind(number, manifest_row, names, overrides, catalog_kinds, generated=False):
    if number in overrides:
        return overrides[number]
    if manifest_row.get("kind"):
        return manifest_row["kind"]
    known = {catalog_kinds.get(name) for name in names}
    known.discard(None)
    if "DH" in known or any(name.startswith("DHugr") for name in names):
        return "DH"
    if "EX" in known and any(re.fullmatch(r"WF\d+sci(?:-\d+)?", n) for n in names):
        if generated:
            return "WF"  # The native WF sweep can include opportunistic recurring targets.
        raise ValueError(f"Period {number} contains EX and WF pointings; specify its period program")
    if "EX" in known:
        return "EX"
    if any(re.fullmatch(r"WF\d+sci(?:-\d+)?", n) for n in names):
        return "WF"
    return next(iter(known)) if len(known) == 1 else "science"


def _optional_visit_rows(directory, optional_temp):
    """Index only commands emitted as project temp, even when WF uses the same field name."""
    if optional_temp is None:
        comparison = directory / "comparison.json"
        if not comparison.exists():
            return {}
        prior = json.loads(comparison.read_text(encoding="utf-8")).get("trial", {}).get("temp", [])
        visits = ((r["period_number"], r["row_in_period"], r["target_id"], r["object_name"], r["band"])
                  for r in prior if r.get("origin") == "project_optional")
    else:
        visits = ((v["period"], v["row"], t["target_id"], v["object_name"], band)
                  for t in optional_temp for band, outcome in t["bands"].items() for v in outcome.get("visits", []))
    result = {}
    for period, row, target, name, band in visits:
        if (period, row) in result:
            raise ValueError(f"Multiple project temp visits claim period {period}, row {row}")
        result[period, row] = (target, name, band)
    return result


def load_periods(directory, night, profile, targets, temp_names, *, period_programs=None, generated=False,
                 optional_temp=None):
    """Return source periods, the backbone without selected temp names, and their former rows.

    The index defines real boundaries. Raw and merged files can differ in DH names
    and pointing corrections. Physical positions always come from the merged list.
    A period program can be specified for a legacy index without a kind column.
    """
    directory = Path(directory).resolve()
    final = _read_csv(directory / night.strftime("%y%m%d_daily_update.csv"))
    overrides = {int(k): v for k, v in (period_programs or {}).items()}
    temp_names = set(temp_names)
    optional_rows = _optional_visit_rows(directory, optional_temp)
    grid_provenance = generated or optional_temp is not None or bool(optional_rows)
    if not grid_provenance and (directory / "night-plan.json").is_file():
        night_plan = json.loads((directory / "night-plan.json").read_text(encoding="utf-8"))
        grid_provenance = "optional_temp" in night_plan
    program_names = native_program_names(profile, targets)
    deep = {t["field_id"]: t for t in targets if t["program"] == "DH" and t.get("log_name")}
    catalog = {t["log_name"]: t["program"].split(".")[0] for t in targets if t.get("log_name")}
    manifest = config.table(directory / "index.csv", (
        "period", "filename", "exposures", "merged_first_data_row", "merged_last_data_row"))
    if not manifest:
        raise ValueError("Empty period index")
    zone = ZoneInfo(profile["timezone"])
    boundary = profile.get("night_boundary_hour", 12)
    used = 0
    originals, periods, removed = [], [], []
    filenames = set()
    for number, entry in enumerate(manifest):
        filename = entry["filename"]
        path = directory / filename
        if (int(entry["period"]) != number or Path(filename).name != filename
                or path.resolve().parent != directory or filename in filenames
                or int(entry["merged_first_data_row"]) != used + 1):
            raise ValueError(f"Invalid period index entry {number}")
        filenames.add(filename)
        raw = _read_csv(path)
        stop = used + len(raw)
        if int(entry["exposures"]) != len(raw) or int(entry["merged_last_data_row"]) != stop or stop > len(final):
            raise ValueError(f"Period {number} row count differs from the index")
        source_rows, kept = [], []
        released_start = None
        for i, (r, f) in enumerate(zip(raw, final[used:stop]), used + 1):
            if not native_exposure_matches(r, f, deep):
                raise ValueError(f"Period {number}, full-night data row {i}: exposure mismatch")
            start, seconds = _utc_from_jd(f[1]), float(f[5])
            end = start + timedelta(seconds=seconds)
            if any(observing_night(t, zone, boundary) != night for t in (start, end - timedelta(microseconds=1))):
                raise ValueError(f"Full-night data row {i} is outside observing night {night}")
            position = native_pointing(f[2], f[3])
            if not all(math.isfinite(v) for v in (position.ra.deg, position.dec.deg)):
                raise ValueError(f"Invalid commanded coordinates in full-night data row {i}")
            row = dict(start=start, end=end, original_start=start, seconds=seconds, band=f[4],
                       target_id=f[0], object_name=f[0], ra_deg=float(position.ra.deg),
                       dec_deg=float(position.dec.deg), source_row=i, source_period=number,
                       raw_native=r, final_native=f)
            optional = optional_rows.pop((number, i - used - 1), None)
            if optional:
                target_id, name, band = optional
                if (name, band) != (f[0], f[4]):
                    raise ValueError(f"Project temp metadata differs from the command in period {number}, row {i - used - 1}")
                row["optional_temp_id"] = target_id
            if optional or f[0] in temp_names or overrides.get(number, entry.get("kind")) == "temp":
                row["program"] = "temp"
            else:
                row["program"] = native_program(f[0], program_names, grid_provenance=grid_provenance)
            source_rows.append(row)
            if row.get("optional_temp_id") in temp_names or f[0] in temp_names:
                removed.append(row)
                if released_start is None:
                    released_start = start
            else:
                retained = dict(row, released_before=released_start is not None)
                if released_start is not None:
                    retained["released_start"] = released_start
                kept.append(retained)
                released_start = None
        for key, value in (("first_shutter_open_utc", source_rows[0]["start"]),
                           ("last_shutter_close_utc", source_rows[-1]["end"])):
            if entry.get(key) and abs((config.instant(entry[key]) - value).total_seconds()) > .011:
                raise ValueError(f"Period {number}: {key} differs from exposure times")
        backbone_names = [r["object_name"] for r in source_rows if "optional_temp_id" not in r]
        kind = (_period_kind(number, entry, backbone_names, overrides, catalog, generated)
                if backbone_names else overrides.get(number) or entry.get("kind") or "temp")
        original = dict(id=str(number), kind=kind, rows=source_rows)
        originals.append(original)
        if kept:
            periods.append(dict(original, rows=kept))
        used = stop
    if optional_rows:
        raise ValueError(f"Project temp metadata points outside the schedule: {sorted(optional_rows)}")
    if used != len(final) or set(overrides).difference(range(len(manifest))):
        raise ValueError("Full-night rows or period program assignments are outside the index")
    return dict(directory=directory, night=night, periods=periods, original_periods=originals, removed=removed)


def _trial_destination(directory, source, obs):
    directory = Path(directory).resolve()
    obs = obs.resolve()
    if directory == source or source in directory.parents or directory in source.parents:
        raise ValueError("Choose a separate trial directory outside the input schedule")
    if directory == obs or (obs in directory.parents and re.fullmatch(r"\d{6}", directory.relative_to(obs).parts[0])):
        raise ValueError("Choose a trial directory outside the official observing-night directories")
    if directory.exists() and (not directory.is_dir() or any(directory.iterdir())):
        raise ValueError(f"Trial directory is not empty: {directory}")
    return directory


def _make_tables(rows, site):
    """Return raw and commanded data columns; recalculate time and altitude for changed rows."""
    raw_table, final_table = [], []
    moved, raw_positions = [], []
    for i, row in enumerate(rows):
        if row.get("source_row") is not None:
            raw, final = list(row["raw_native"]), list(row["final_native"])
        else:
            ra = row["ra_deg"] * u.deg
            dec = row["dec_deg"] * u.deg
            position = SkyCoord(ra, dec)
            final = [row["object_name"], "", position.ra.to_string(unit=u.hourangle, sep="hms", precision=8, pad=True),
                     position.dec.to_string(unit=u.deg, sep="dms", precision=8, pad=True, alwayssign=True),
                     row["band"], format(row["seconds"], "g"), ""]
            raw = final.copy()
        raw_table.append(raw)
        final_table.append(final)
        if row["start"] != row.get("original_start"):
            moved.append(i)
            raw_positions.append(native_pointing(raw[2], raw[3]))
    if moved:
        with iers.conf.set_temp("auto_download", False), iers.conf.set_temp("auto_max_age", None):
            times = Time([rows[i]["start"] for i in moved], scale="utc")
            frame = AltAz(obstime=times, location=site, pressure=0 * u.hPa)
            raw_alt = SkyCoord(raw_positions).transform_to(frame).alt.deg
            final_alt = SkyCoord([rows[i]["ra_deg"] for i in moved], [rows[i]["dec_deg"] for i in moved],
                                 unit=u.deg, frame="icrs").transform_to(frame).alt.deg
        for i, jd, raw_a, final_a in zip(moved, times.jd, raw_alt, final_alt):
            raw_table[i][1] = final_table[i][1] = f"{jd:.10f}"
            raw_table[i][6], final_table[i][6] = f"{raw_a:.10f}", f"{final_a:.10f}"
    return raw_table, final_table


def _csv(path, data):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(("", "Unnamed: 0", *COLUMNS))
        writer.writerows(data)


def _plot(path, periods, night_label, profile, *, empty_interval=None, status="Trial"):
    rows = [row for period in periods for row in period["rows"]]
    starts = [r["start"] for r in rows]
    stops = [r["start"] + timedelta(seconds=r["seconds"]) for r in rows]
    start, stop = (min(starts), max(stops)) if rows else empty_interval
    draft = dict(project=profile["project"], night=night_label, status=status,
                 start_utc=_iso(start), end_utc=_iso(stop),
                 exposures=[dict(commanded_ra_deg=r["ra_deg"], commanded_dec_deg=r["dec_deg"], band=r["band"],
                                 program="temp" if p["kind"] == "temp" else r.get("program"))
                            for p in periods for r in p["rows"]])
    render_daily_plan(path, draft, profile)


def plot_period_maps(directory, periods, night, profile, *, status="Trial"):
    """Plot temp blocks with the WF or DH period closest in shutter time."""
    hosts = [i for i, period in enumerate(periods) if period["kind"] in {"WF", "DH"}]
    groups = {i: [i] for i, period in enumerate(periods) if period["kind"] != "temp"}
    for i, period in enumerate(periods):
        if period["kind"] != "temp" or not hosts:
            continue
        # Measure the idle time between the two blocks. Prefer the following host on a tie.
        def gap(host):
            first, second = sorted((i, host))
            last_row = periods[first]["rows"][-1]
            close = last_row["start"] + timedelta(seconds=last_row["seconds"])
            return periods[second]["rows"][0]["start"] - close, host < i

        groups[min(hosts, key=gap)].append(i)

    tag = night.strftime("%y%m%d")
    for host, members in groups.items():
        label = f"{night} · Period {host} · {periods[host]['kind']}"
        if len(members) > 1:
            label += " + temp " + ", ".join(str(i) for i in members if i != host)
        path = directory / f"obs_seq2layer_{tag}_{host}.png"
        _plot(path, [periods[i] for i in sorted(members)], label, profile, status=status)


def write_trial(directory, night, profile, loaded, result, *, reports=None, plot_status="Trial"):
    """Install an entire new trial directory; all maps use the final commanded positions."""
    directory = _trial_destination(directory, loaded["directory"], profile["_root"] / "obs")
    periods = result["periods"]
    if night != loaded["night"] or any(not p["rows"] for p in periods):
        raise ValueError("Each output period must contain exposures for the input observing night")
    rows = [row for p in periods for row in p["rows"]]
    science = [row["source_row"] for row in rows if row.get("source_row") is not None]
    expected = [row["source_row"] for p in loaded["periods"] for row in p["rows"]]
    if science != expected:
        raise ValueError("Trial science rows differ in count or order from the input")
    spans = [(r["start"], r["start"] + timedelta(seconds=r["seconds"])) for r in rows]
    if any((b[0] - a[1]).total_seconds() < -.001 for a, b in zip(spans, spans[1:])):
        raise ValueError("Trial output contains overlapping exposures")
    reports = reports or {}
    for name in reports:
        if Path(name).name != name or not name.endswith(".json"):
            raise ValueError("Trial report names must be local JSON filenames")
    site = earth_location(config.telescope_site(profile))
    directory.parent.mkdir(parents=True, exist_ok=True)
    tag = night.strftime("%y%m%d")
    with TemporaryDirectory(prefix=".period-trial-", dir=directory.parent) as scratch:
        stage = Path(scratch) / "night"
        stage.mkdir()
        with (stage / "index.csv").open("w", newline="", encoding="utf-8") as stream:
            index = csv.writer(stream)
            index.writerow(("period", "filename", "exposures", "first_shutter_open_utc",
                            "last_shutter_close_utc", "merged_first_data_row", "merged_last_data_row",
                            "kind", "source_period"))
            merged = []
            for i, period in enumerate(periods):
                segment = period["rows"]
                first = len(merged) + 1
                raw, final = _make_tables(segment, site)
                name = f"obs_seq2layer_{tag}_update_{i}.csv"
                _csv(stage / name, ((j, j, *r) for j, r in enumerate(raw)))
                merged.extend((j, j, *r) for j, r in enumerate(final))
                stop = segment[-1]["start"] + timedelta(seconds=segment[-1]["seconds"])
                index.writerow((i, name, len(segment), _iso(segment[0]["start"]), _iso(stop),
                                first, len(merged), period["kind"], segment[0].get("source_period", "")))
        plot_period_maps(stage, periods, night, profile, status=plot_status)
        _csv(stage / f"{tag}_daily_update.csv", merged)
        original = loaded["original_periods"]
        source_interval = original[0]["rows"][0]["start"], original[-1]["rows"][-1]["end"]
        _plot(stage / f"{tag}_daily_update.png", periods, str(night), profile, empty_interval=source_interval, status=plot_status)
        write_pointing_atlas(stage / f"{tag}_pointing_detail.pdf", periods, night, profile, status=plot_status)
        for name, value in reports.items():
            (stage / name).write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                                      encoding="utf-8")
        stage.rename(directory)
    return directory
