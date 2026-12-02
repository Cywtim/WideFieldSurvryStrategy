"""Convert a WFST nightly CSV to the shared exposure schema for selected targets."""

import argparse
import csv
import json
import math
import os
import re
import tempfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from zoneinfo import ZoneInfo, ZoneInfoNotFoundError

from .config import load as load_profile
from .history import EXPOSURE_COLUMNS


def _read_targets(path):
    keys = set()
    names = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not {"program", "target_id"} <= set(reader.fieldnames or []):
            raise ValueError("target table needs program and target_id")
        for row in reader:
            key = row["program"].strip(), row["target_id"].strip()
            if key in keys or not all(key):
                raise ValueError(f"{path}:{reader.line_num}: missing or duplicate target {key}")
            keys.add(key)
            name = (row.get("log_name") or "").strip()
            if name:
                if name in names:
                    raise ValueError(f"ambiguous log_name {name!r} in target table")
                names[name] = key
    return keys, names


def _stamp(identifier, zone):
    match = re.fullmatch(r"SCI(\d{6}_\d{2}_\d{2}_\d{2})", identifier)
    if not match:
        raise ValueError(f"unsupported science exposure ID {identifier!r}")
    local = datetime.strptime("20" + match[1], "%Y%m%d_%H_%M_%S")
    stamp = local.replace(tzinfo=zone)
    if stamp.utcoffset() != stamp.replace(fold=1).utcoffset():
        raise ValueError(f"ambiguous or nonexistent local time {local} in {zone}")
    return stamp.astimezone(timezone.utc).isoformat()


def _quality(row, limits):
    try:
        e, f, b, s = [float(row.get(k, "")) for k in
                      ("Ellipticity", "FWHM", "Background", "N_Sources")]
    except (ValueError, TypeError):
        return "pending"
    if not all(map(math.isfinite, (e, f, b, s))):
        return "pending"
    if e < limits.max_ellipticity and f < limits.max_fwhm and b < limits.max_background and s > limits.min_sources:
        return "accepted"
    return "rejected"


def convert(args):
    zone = ZoneInfo(args.id_timezone)
    targets_path = args.targets
    profile_path = getattr(args, "profile", None)
    project = args.project
    geometry = {}
    inputs = [args.input]
    if profile_path:
        profile, targets = load_profile(profile_path)
        canonical_targets = profile["_root"] / profile["targets"]
        if targets_path and not targets_path.samefile(canonical_targets):
            raise ValueError("--targets must match the catalog in --profile")
        if project and project != profile["project"]:
            raise ValueError("--project must match the project ID in --profile")
        targets_path = canonical_targets
        project = profile["project"]
        geometry = {(t["program"], t["target_id"]): (t.get("grid"), t.get("grid_version"))
                    for t in targets if t.get("grid_version")}
        inputs.append(profile_path)
        for grid in profile.get("grids", {}).values():
            inputs.append(profile["_root"] / grid["catalog"])
            if grid.get("groups"):
                inputs.append(profile["_root"] / grid["groups"])
    if not targets_path:
        raise ValueError("supply --targets or --profile to select the target catalog")
    keys, names = _read_targets(targets_path)
    inputs.append(targets_path)
    if any(args.output.resolve() == path.resolve() or
           (args.output.exists() and args.output.samefile(path)) for path in inputs):
        raise ValueError("output must differ from input, profile and catalog files")
    for limit in (args.max_ellipticity, args.max_fwhm, args.max_background, args.min_sources):
        if not math.isfinite(limit):
            raise ValueError("quality thresholds must be finite")
    counts = Counter()
    optional_fields = ("source_object", "ra_deg", "dec_deg", "source_path")
    if project:
        optional_fields += ("project",)
    if profile_path:
        optional_fields += ("grid", "grid_version")
    tmp = None
    try:
        with args.input.open(encoding="utf-8-sig", newline="") as src:
            reader = csv.DictReader(src)
            required = {"ID", "Object", "Filter", "ExposureTime"}
            missing = required - set(reader.fieldnames or [])
            if missing:
                raise ValueError(f"missing log columns: {', '.join(sorted(missing))}")
            with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="",
                                             dir=args.output.parent, delete=False) as dst:
                tmp = Path(dst.name)
                writer = csv.DictWriter(dst, fieldnames=EXPOSURE_COLUMNS + optional_fields)
                writer.writeheader()
                for row in reader:
                    counts["input"] += 1
                    name = (row["Object"] or "").strip()
                    if name.lower().startswith("focus"):
                        counts["skipped_focus"] += 1
                        continue
                    key = names.get(name)
                    if not key:
                        match = re.fullmatch(r"WF(\d+)sci(?:-\d+)?", name)
                        if match and (args.wf_program, match[1]) in keys:
                            key = args.wf_program, match[1]
                    if not key:
                        counts["skipped_unmapped"] += 1
                        continue
                    try:
                        seconds = float(row["ExposureTime"])
                        band = (row["Filter"] or "").strip()
                        if not math.isfinite(seconds) or seconds <= 0 or not band:
                            raise ValueError("expected a band and a positive exposure time")
                        identifier = row["ID"].strip()
                        timestamp = _stamp(identifier, zone)
                    except (ValueError, TypeError, AttributeError) as exc:
                        raise ValueError(f"{args.input}:{reader.line_num}: {exc}") from exc
                    quality = _quality(row, args)
                    record = dict(exposure_id=identifier, observed_at=timestamp, program=key[0],
                                  target_id=key[1], band=band, seconds=seconds, quality=quality,
                                  source_object=name, ra_deg=row.get("RA", ""),
                                  dec_deg=row.get("Dec", ""), source_path=str(args.input))
                    if project:
                        record["project"] = project
                    if key in geometry:
                        record["grid"], record["grid_version"] = geometry[key]
                    writer.writerow(record)
                    counts[quality] += 1
                    counts["written"] += 1
        os.replace(tmp, args.output)
        tmp = None
    finally:
        if tmp is not None:
            tmp.unlink(missing_ok=True)
    return {"output": str(args.output), "id_timezone": args.id_timezone,
            "cuts": {k: getattr(args, k) for k in
                     ("max_ellipticity", "max_fwhm", "max_background", "min_sources")},
            "counts": {k: counts[k] for k in ("input", "written", "accepted", "rejected",
                                              "pending", "skipped_focus", "skipped_unmapped")}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="WFST nightly CSV")
    parser.add_argument("--targets", type=Path, help="target CSV with optional log_name column; may be supplied by the profile")
    parser.add_argument("--profile", type=Path, help="project profile for the source night's grid and target catalog")
    parser.add_argument("--output", type=Path, required=True, help="normalized CSV for this input snapshot")
    parser.add_argument("--project", help="stamp each output record with the selected project ID")
    parser.add_argument("--id-timezone", required=True, help="IANA zone used in the source SCI timestamps")
    parser.add_argument("--wf-program", default="WF", help="target program for WF<number>sci and numeric dither suffixes")
    parser.add_argument("--min-sources", type=float, required=True, help="strict lower bound; the saved notebook code uses 700")
    parser.add_argument("--max-ellipticity", type=float, default=0.15)
    parser.add_argument("--max-fwhm", type=float, default=2.5)
    parser.add_argument("--max-background", type=float, default=7000)
    try:
        result = convert(parser.parse_args())
    except (ValueError, OSError, ZoneInfoNotFoundError) as exc:
        parser.exit(2, f"import error: {exc}\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
