"""Normalize a survey's exposure CSV using a project-owned JSON mapping."""

import argparse
import csv
import json
import math
import os
from datetime import datetime, timezone
from pathlib import Path
from tempfile import NamedTemporaryFile
from zoneinfo import ZoneInfo, ZoneInfoNotFoundError

from .history import EXPOSURE_COLUMNS


def _timestamp(value, zone):
    if "T" not in value and " " not in value:
        raise ValueError("observed_at must include both a date and a time")
    if value.endswith("Z"):
        value = value[:-1] + "+00:00"
    stamp = datetime.fromisoformat(value)
    if stamp.utcoffset() is not None:
        return stamp.astimezone(timezone.utc).isoformat()
    if zone is None:
        raise ValueError("a naive observed_at requires a timezone in the mapping")
    # Round trips exclude nonexistent local times. Two distinct UTC instants
    # survive when clocks turn back, so the source must provide an offset.
    candidates = set()
    for fold in (0, 1):
        utc = stamp.replace(tzinfo=zone, fold=fold).astimezone(timezone.utc)
        if utc.astimezone(zone).replace(tzinfo=None) == stamp:
            candidates.add(utc)
    if len(candidates) != 1:
        raise ValueError(f"nonexistent or ambiguous local time {value!r} in {zone}; supply an offset")
    return candidates.pop().isoformat()


def _mapping(spec):
    if not isinstance(spec, dict) or set(spec) - {"columns", "quality", "timezone"}:
        raise ValueError("mapping needs columns, quality and optionally timezone")
    columns = spec.get("columns")
    if not isinstance(columns, dict) or set(columns) != set(EXPOSURE_COLUMNS):
        raise ValueError("columns must map each of: " + ", ".join(EXPOSURE_COLUMNS))
    if any(not isinstance(v, str) or not v.strip() for v in columns.values()):
        raise ValueError("each mapped source column needs a nonempty name")
    if len(set(columns.values())) != len(columns):
        raise ValueError("source column names must be distinct")
    quality = spec.get("quality")
    if not isinstance(quality, dict) or not quality or any(
        value not in ("accepted", "rejected", "pending") for value in quality.values()
    ):
        raise ValueError("quality must map source flags to accepted, rejected or pending")
    zone = spec.get("timezone")
    if zone is not None and (not isinstance(zone, str) or not zone.strip()):
        raise ValueError("timezone must be an IANA timezone name")
    try:
        return columns, quality, ZoneInfo(zone) if zone is not None else None
    except ZoneInfoNotFoundError as exc:
        raise ValueError(f"unknown timezone {zone!r}") from exc


def convert(source, mapping, output):
    source, mapping, output = Path(source), Path(mapping), Path(output)
    if any(output.resolve() == f.resolve() or (output.exists() and output.samefile(f))
           for f in (source, mapping)):
        raise ValueError("output must be distinct from the input CSV and mapping")
    columns, aliases, zone = _mapping(json.loads(mapping.read_text(encoding="utf-8-sig")))
    count = 0
    temp_path = None
    try:
        with source.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, strict=True)
            header = reader.fieldnames or []
            if len(header) != len(set(header)):
                raise ValueError("duplicate source column names")
            missing = set(columns.values()) - set(header)
            if missing:
                raise ValueError("missing source columns: " + ", ".join(sorted(missing)))
            output.parent.mkdir(parents=True, exist_ok=True)
            with NamedTemporaryFile(mode="w", encoding="utf-8", newline="",
                                    dir=output.parent, delete=False) as tmp:
                temp_path = Path(tmp.name)
                writer = csv.DictWriter(tmp, fieldnames=EXPOSURE_COLUMNS)
                writer.writeheader()
                for record in reader:
                    try:
                        if None in record or any(v is None for v in record.values()):
                            raise ValueError("row width differs from the header")
                        row = {field: record[key].strip() for field, key in columns.items()}
                        for field in ("exposure_id", "program", "target_id", "band"):
                            if not row[field]:
                                raise ValueError(f"empty {field}")
                        if row["quality"] not in aliases:
                            raise ValueError(f"unknown quality flag {row['quality']!r}")
                        row["quality"] = aliases[row["quality"]]
                        row["observed_at"] = _timestamp(row["observed_at"], zone)
                        sec = float(row["seconds"])
                        if sec <= 0 or not math.isfinite(sec):
                            raise ValueError("seconds must be finite and positive")
                        writer.writerow(row)
                        count += 1
                    except ValueError as exc:
                        raise ValueError(f"{source}, line {reader.line_num}: {exc}") from exc
        os.replace(temp_path, output)
    finally:
        if temp_path is not None:
            temp_path.unlink(missing_ok=True)
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--spec", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    try:
        count = convert(args.input, args.spec, args.output)
    except (ValueError, OSError, csv.Error) as exc:
        parser.exit(2, f"import_csv: {exc}\n")
    print(f"{count} exposure records written to {args.output}")


if __name__ == "__main__":
    main()
