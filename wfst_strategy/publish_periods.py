"""Publish one finished WFST notebook run in obs/YYMMDD/ beside the project profile."""

import argparse
import csv
from datetime import date, datetime, time, timedelta, timezone
import fcntl
import math
import os
from pathlib import Path
import re
import shutil
import sys
from tempfile import TemporaryDirectory
from zoneinfo import ZoneInfo

from . import config
from .history import observing_night


NATIVE_CSV = re.compile(r"(obs_seq2layer[\w-]*?)_(\d{6})_update_(\d+)\.csv")
NATIVE_PNG = re.compile(r"(obs_seq2layer[\w-]*?)_(\d{6})_(\d+)\.png")
COLUMNS = tuple("0123456")


def _periods(paths, pattern, utc_dates):
    indexed = {}
    for path in paths:
        match = pattern.fullmatch(path.name)
        if not match or match[2] not in utc_dates:
            raise ValueError(f"Unexpected filename for this observing night: {path.name}")
        number = int(match[3])
        if number in indexed:
            raise ValueError(f"Duplicate period {number}: {path}")
        indexed[number] = (match[1], match[2], path)
    if sorted(indexed) != list(range(len(indexed))):
        raise ValueError("Expected consecutive period numbers beginning at 0")
    return [indexed[i] for i in range(len(indexed))]


def _read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        headers = reader.fieldnames or []
        if not set(COLUMNS).issubset(headers) or len(headers) != len(set(headers)):
            raise ValueError(f"{path.name}: expected the native WFST columns 0 through 6")
        rows = []
        for line, row in enumerate(reader, 2):
            if None in row or not all(row[key] and row[key].strip() for key in COLUMNS):
                raise ValueError(f"{path.name}:{line}: incomplete exposure row")
            rows.append(tuple(row[key].strip() for key in COLUMNS))
    if not rows:
        raise ValueError(f"{path.name}: empty exposure list")
    return rows


def _coordinate(row):
    from astropy import units as u
    from astropy.coordinates import SkyCoord

    ra_unit = u.hourangle if any(ch in row[2] for ch in (":", "h")) else u.deg
    return SkyCoord(row[2], row[3], unit=(ra_unit, u.deg))


def _same_pointing(raw, final, deep_fields):
    """Account for CSV rounding and the notebook's final-only DH correction."""
    if raw[0] == final[0]:
        if raw[2:4] == final[2:4] or _coordinate(raw).separation(_coordinate(final)).arcsec < 1:
            return True
    numbered = re.fullmatch(r"DHugr(\d+)(\w*)", raw[0])
    if not numbered or numbered[1] not in deep_fields:
        return False
    target = deep_fields[numbered[1]]
    suffix = numbered[2] if numbered[2] != "sci" else ""
    if final[0] not in (raw[0], target["log_name"] + suffix):
        return False
    if raw[2:4] == final[2:4]:
        return True
    from astropy.coordinates import SkyCoord
    expected = SkyCoord(target["ra_deg"], target["dec_deg"], unit="deg")
    return _coordinate(final).separation(expected).arcsec < 1


def native_exposure_matches(raw, merged, deep_fields):
    """Compare a period row to its final exposure, allowing native rounding and DH correction."""
    jd, seconds, altitude = (float(raw[i]) for i in (1, 5, 6))
    final_altitude = float(merged[6])
    return (all(math.isfinite(x) for x in (jd, seconds, altitude, final_altitude))
            and seconds > 0
            and math.isclose(jd, float(merged[1]), rel_tol=0, abs_tol=0.01 / 86400)
            and raw[4] == merged[4] and seconds == float(merged[5])
            and (math.isclose(altitude, final_altitude, rel_tol=0, abs_tol=0.01)
                 or (raw[0].startswith("DHugr") and raw[2:4] != merged[2:4]))
            and _same_pointing(raw, merged, deep_fields))


def _utc_from_jd(jd):
    from astropy.time import Time
    return Time(float(jd), format="jd", scale="utc").to_datetime(timezone=timezone.utc)


def _iso(stamp):
    rounded = stamp + timedelta(microseconds=500)
    return rounded.isoformat(timespec="milliseconds")


def _write_index(stage, final_csv, periods, night, profile, targets):
    final = _read_csv(final_csv)
    zone = ZoneInfo(profile["timezone"])
    boundary = profile.get("night_boundary_hour", 12)
    change = profile.get("instrument", {}).get("filter_change_seconds", 0)
    deep_fields = {t["field_id"]: t for t in targets if t["program"] == "DH" and t.get("log_name")}
    used = 0
    short_gaps = 0
    previous_end = None
    previous_band = None
    with (stage / "index.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(("period", "filename", "exposures", "first_shutter_open_utc",
                         "last_shutter_close_utc", "merged_first_data_row", "merged_last_data_row"))
        for number, (_, _, source) in enumerate(periods):
            rows = _read_csv(stage / source.name)
            if used + len(rows) > len(final):
                raise ValueError("The periods contain more rows than the full-night list")
            first = None
            for offset, raw in enumerate(rows):
                merged = final[used + offset]
                if not native_exposure_matches(raw, merged, deep_fields):
                    raise ValueError(f"{source.name} exposure {offset + 1} differs from the full-night list or is invalid")
                start = _utc_from_jd(raw[1])
                end = start + timedelta(seconds=float(raw[5]))
                instants = (start, end - timedelta(microseconds=1))
                if any(observing_night(stamp, zone, boundary) != night for stamp in instants):
                    raise ValueError(f"{source.name} exposure {offset + 1} is outside observing night {night}")
                if previous_end is not None:
                    gap = (start - previous_end).total_seconds()
                    minimum = change if raw[4] != previous_band else 0
                    if gap < minimum - 0.001:
                        short_gaps += 1
                if first is None:
                    first = start
                previous_end, previous_band = end, raw[4]
            writer.writerow((number, source.name, len(rows), _iso(first), _iso(previous_end),
                             used + 1, used + len(rows)))
            used += len(rows)
    if used != len(final):
        raise ValueError("The full-night list contains rows missing from the supplied periods")
    if short_gaps:
        print(f"Timing advisory: {short_gaps} exposure gap(s) shorter than the configured minimum", file=sys.stderr)


def _check_png(path):
    from PIL import Image

    with Image.open(path) as img:
        if img.format != "PNG":
            raise ValueError(f"{path.name}: expected a PNG image")
        img.verify()
    with Image.open(path) as img:
        img.load()


def _commit(directory, stage, allowed_images, replace):
    # The generic planner and the native publisher lock the same directory.
    directory.mkdir(exist_ok=True)
    fd = os.open(directory, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        products = sorted(stage.iterdir())
        names = {p.name for p in products}
        stale = []
        for old in directory.iterdir():
            is_period = NATIVE_CSV.fullmatch(old.name) or NATIVE_PNG.fullmatch(old.name)
            if not is_period or old.name in names:
                continue
            if not replace:
                if old.name in allowed_images:
                    continue
                raise ValueError(f"Existing period file is outside the supplied run: {old}")
            stale.append(old)

        changes = []
        for product in products:
            dest = directory / product.name
            if dest.is_symlink() or (dest.exists() and not dest.is_file()):
                raise ValueError(f"Expected a regular output file at {dest}")
            if dest.exists():
                if product.read_bytes() == dest.read_bytes():
                    continue
                if not replace:
                    raise ValueError(f"An existing published file differs: {dest} (use --replace to revise this night)")
            changes.append((product, dest))

        with TemporaryDirectory(prefix=".previous-", dir=stage.parent) as backup_dir:
            backup = Path(backup_dir)
            for dest in [d for _, d in changes] + stale:
                if dest.is_symlink() or (dest.exists() and not dest.is_file()):
                    raise ValueError(f"Expected a regular output file at {dest}")
                if dest.exists():
                    os.link(dest, backup / dest.name)

            applied = []
            try:
                for product, dest in changes:
                    if (backup / dest.name).exists():
                        os.replace(product, dest)
                    else:
                        os.link(product, dest)
                    applied.append(dest)
                for dest in stale:
                    dest.unlink()
                    applied.append(dest)
            except BaseException:
                for dest in reversed(applied):
                    previous = backup / dest.name
                    if previous.exists():
                        os.replace(previous, dest)
                    else:
                        dest.unlink()
                raise
    finally:
        os.close(fd)


def publish(profile, targets, night, full_csv, full_png, period_csvs, period_pngs=(), *, replace=False):
    """Validate and publish files supplied by the notebook's current run."""
    obs = profile["_root"] / "obs"
    zone = ZoneInfo(profile["timezone"])
    boundary = time(profile.get("night_boundary_hour", 12))
    if night is None:
        first = _read_csv(full_csv)[0]
        night = observing_night(_utc_from_jd(first[1]), zone, boundary.hour)
    tag = night.strftime("%y%m%d")
    local_start = datetime.combine(night, boundary, tzinfo=zone)
    utc_dates = {stamp.astimezone(timezone.utc).strftime("%y%m%d") for stamp in
                 (local_start, local_start + timedelta(days=1, microseconds=-1))}
    csvs = _periods(period_csvs, NATIVE_CSV, utc_dates)
    pngs = _periods(period_pngs, NATIVE_PNG, utc_dates)
    if not csvs or len({stem for stem, _, _ in csvs}) != 1:
        raise ValueError("Supply the numbered CSVs from one notebook run")
    if pngs and [p[:2] for p in pngs] != [p[:2] for p in csvs]:
        raise ValueError("Supply the matching PNG for every period, or omit --period-png")
    images = {p.name.replace("_update_", "_").removesuffix(".csv") + ".png" for _, _, p in csvs}
    for file in [full_csv] + ([full_png] if full_png is not None else []):
        dated = re.fullmatch(r"(\d{6})_daily_update\.(?:csv|png)", file.name)
        if (dated and dated[1] != tag) or NATIVE_CSV.fullmatch(file.name) or NATIVE_PNG.fullmatch(file.name):
            raise ValueError(f"Expected a full-night product for {night}: {file}")

    obs.mkdir(parents=True, exist_ok=True)
    full_stem = f"{tag}_daily_update"
    directory = obs / tag
    with TemporaryDirectory(prefix=".periods-", dir=obs) as scratch:
        stage = Path(scratch)
        products = [(full_csv, full_stem + ".csv")] + [(p, p.name) for _, _, p in csvs + pngs]
        if full_png is not None:
            products.append((full_png, full_stem + ".png"))
        for source, dest in products:
            shutil.copyfile(source, stage / dest)
            if dest.endswith(".png"):
                _check_png(stage / dest)
        _write_index(stage, stage / (full_stem + ".csv"), csvs, night, profile, targets)
        if full_png is None:
            from .plot_native_night import render_native_night
            render_native_night(stage / (full_stem + ".csv"), stage / (full_stem + ".png"), night, profile,
                                targets=targets)
        _commit(directory, stage, images, replace)
    return directory


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, epilog=(
        "Use the merged, DH-corrected full-night CSV. The default sky map is generated from that CSV. "
        "Supply exactly this run's numbered period files; shell order is immaterial. "
        "An identical delivery is repeatable. A different published file causes a conflict."))
    parser.add_argument("--profile", type=Path, required=True, help="Telescope project JSON")
    parser.add_argument("--night", type=date.fromisoformat, help="Local observing night (YYYY-MM-DD); defaults to the first full-night exposure using the profile boundary")
    parser.add_argument("--csv", type=Path, required=True, help="Notebook's merged observing list")
    parser.add_argument("--png", type=Path, help="Use a supplied sky map rendered from the merged CSV")
    parser.add_argument("--period-csv", type=Path, nargs="+", required=True, help="Current native *_update_N.csv files")
    parser.add_argument("--period-png", type=Path, nargs="+", default=[], help="Optional current native *_N.png files")
    parser.add_argument("--replace", action="store_true", help="Replace this night’s published run and retire omitted native period files")
    args = parser.parse_args(argv)
    try:
        profile, targets = config.load(args.profile)
        print(publish(profile, targets, args.night, args.csv, args.png, args.period_csv, args.period_png, replace=args.replace))
    except (ValueError, KeyError, OSError, OverflowError, ImportError, csv.Error, SyntaxError) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
