"""Export a selected partition of a trusted legacy WFST pointing catalog."""

import argparse
import csv
import json
import math
import os
import re
import tempfile
from pathlib import Path

import numpy as np


def select_groups(expression, available):
    selected = set()
    for token in expression.split(","):
        match = re.fullmatch(r"(\d+)(?:-(\d+))?", token.strip())
        if not match:
            raise ValueError(f"Invalid group range: {token}")
        lower, upper = int(match[1]), int(match[2] or match[1])
        ids = {n for n in available if lower <= n <= upper}
        if upper < lower or len(ids) != upper - lower + 1:
            raise ValueError(f"Unavailable or reversed group range: {token}")
        if ids & selected:
            raise ValueError(f"Repeated group selection: {token}")
        selected.update(ids)
    return sorted(selected)


def integer_id(value):
    if isinstance(value, (int, np.integer)) and not isinstance(value, (bool, np.bool_)):
        return int(value)
    raise ValueError(f"Expected an integer ID, found {value!r}")


def export(grid_path, groups_path, group_ids, program, output):
    grid = np.load(grid_path, allow_pickle=False)
    if grid.ndim != 1 or not {"field_ID", "ra", "dec"} <= set(grid.dtype.names or ()):
        raise ValueError("Grid needs a 1D structured array with field_ID, ra and dec (radians)")
    coords = {}
    for field in grid:
        key = integer_id(field["field_ID"])
        if key in coords:
            raise ValueError(f"Duplicate field ID {key} in the catalog")
        ra = math.degrees(float(field["ra"]))
        dec = math.degrees(float(field["dec"]))
        if not math.isfinite(ra) or not -90 <= dec <= 90:
            raise ValueError(f"Invalid coordinates for field {key}")
        coords[key] = ra % 360, dec

    # The observatory's legacy group table is a pickled Python dictionary.
    raw = np.load(groups_path, allow_pickle=True).item()
    if not isinstance(raw, dict):
        raise ValueError("Expected a trusted WFST group dictionary")
    groups = {integer_id(k): members for k, members in raw.items()}
    selected = select_groups(group_ids, groups)
    membership = {}
    for group in selected:
        if len(groups[group]) == 0:
            raise ValueError(f"Group {group} is empty")
        for value in groups[group]:
            field = integer_id(value)
            if field not in coords or field in membership:
                raise ValueError(f"Field {field} is absent from the catalog or assigned twice")
            membership[field] = group
    if not program.strip():
        raise ValueError("The program name cannot be empty")

    output = Path(output)
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError(f"Use a new or empty output directory: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = sorted(membership)
    tables = {
        "catalog.csv": (("field_id", "ra_deg", "dec_deg"), ((f, *coords[f]) for f in fields)),
        "groups.csv": (("field_id", "group"), ((f, membership[f]) for f in fields)),
        "targets.csv": (("program", "target_id", "field_id"), ((program, f, f) for f in fields)),
    }
    # Prepare all three files before publishing the directory in one rename.
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "export"
        stage.mkdir()
        for name, (columns, rows) in tables.items():
            with (stage / name).open("w", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(columns)
                writer.writerows(rows)
        os.rename(stage, output)
    return {"program": program, "fields": len(fields), "groups": len(selected),
            "output": str(output)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=Path, required=True, help="Structured .npy of ICRS radians")
    parser.add_argument("--groups", type=Path, required=True,
                        help="Trusted local WFST .npy dictionary (uses pickle)")
    parser.add_argument("--group-ids", required=True, help="Inclusive group IDs, e.g. 0-47 or 0,2-5")
    parser.add_argument("--program", required=True, help="Program name in the receiving profile")
    parser.add_argument("--output-dir", type=Path, required=True, help="New or empty directory")
    args = parser.parse_args()
    try:
        result = export(args.grid, args.groups, args.group_ids, args.program, args.output_dir)
    except (OSError, ValueError, TypeError) as exc:
        parser.exit(2, f"import-grid: {exc}\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
