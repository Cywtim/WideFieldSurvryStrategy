"""Command-line entry points for the survey strategy skill."""
import argparse
import json
import os
import sqlite3
import sys
import tempfile
from datetime import date, timedelta
from pathlib import Path
from zoneinfo import ZoneInfo

from . import __version__, config, history, requests


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=__version__)
    parser.add_argument("--profile", required=True, type=Path, help="Path to this project's JSON profile")
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("validate", help="Check profiles, catalog references and normalized log")
    for command in ("report", "map", "plan"):
        job = sub.add_parser(command)
        job.add_argument("--exposures", type=Path, help="Override normalized CSV for this run")
        if command == "plan":
            job.add_argument("--available-bands", nargs="+", help="Filters available in this allocation")
            job.description = "Draft the allocation and save its daily CSV and sky map next to the profile under obs/."
            job.add_argument("--start", required=True, type=config.instant)
            job.add_argument("--end", required=True, type=config.instant)
        else:
            job.add_argument("--as-of", required=True, type=date.fromisoformat, help="Inclusive observing night")
            job.add_argument("--since", type=date.fromisoformat)
        if command == "map":
            job.add_argument("--band")
        job.add_argument("--output", type=Path, required=(command == "map"))
    temp = sub.add_parser("temp")
    actions = temp.add_subparsers(dest="action", required=True)
    actions.add_parser("list")
    for verb in ("add","edit","cancel"):
        cmd = actions.add_parser(verb)
        cmd.add_argument("--program", required=True)
        cmd.add_argument("--id", required=True)
        if verb == "add":
            cmd.add_argument("--ra", type=float)
            cmd.add_argument("--dec", type=float)
            cmd.add_argument("--from-target", nargs=2, metavar=("PROGRAM","TARGET"))
        if verb != "cancel":
            cmd.add_argument("--start")
            cmd.add_argument("--end")
            cmd.add_argument("--bands", nargs="+")
            cmd.add_argument("--seconds", type=float)
            cmd.add_argument("--count", type=int)
    return parser.parse_args()


def publish(result, output):
    content = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if output is None:
        sys.stdout.write(content)
        return
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=output.parent, delete=False) as stream:
        name = stream.name
        try:
            stream.write(content)
            stream.flush()
            os.replace(name, output)
        finally:
            Path(name).unlink(missing_ok=True)
    print(output)


def run(args):
    profile, catalog = config.load(args.profile)
    if args.command == "temp" and args.action != "list":
        return publish(requests.change(profile, catalog, args), None)
    registered = requests.saved(profile)
    if args.command == "temp":
        return publish({"project": profile["project"], "requests": registered}, None)
    targets = catalog + registered
    keys = {(t["program"], t["target_id"]) for t in targets}
    if len(targets) != len(keys):
        raise ValueError("Catalog and stored requests contain the same program/target ID")
    source = getattr(args, "exposures", None) or profile["_root"] / profile["exposures"]
    output = getattr(args, "output", None)
    destinations = [output] if output else []
    if args.command == "plan":
        from .daily_update import daily_paths, write_daily_pair
        from .planner import plan

        night = history.observing_night(args.start, ZoneInfo(profile["timezone"]), profile.get("night_boundary_hour", 12))
        csv_path, png_path = daily_paths(profile["_root"], night)
        destinations.extend((csv_path, png_path))

    if destinations:
        input_paths = [source, args.profile, profile["_root"] / profile["targets"], requests.database(profile)]
        reference = config.daily_plot_reference(profile)
        if isinstance(reference, Path):
            input_paths.append(reference)
        for grid in profile.get("grids", {}).values():
            input_paths.extend(profile["_root"] / grid[k] for k in ("catalog", "groups") if grid.get(k))
        inputs = {Path(item).resolve() for item in input_paths}
        outputs = {item.resolve() for item in destinations}
        if inputs & outputs:
            raise ValueError("Select an output path distinct from the project inputs")
        if len(outputs) != len(destinations) or any(path.is_dir() or outputs.intersection(path.parents) for path in outputs):
            raise ValueError("The JSON output, daily CSV and daily PNG require distinct file paths")
    if args.command == "validate":
        history.validate_exposures(profile, targets, source)
        return publish({"project": profile["project"], "revision": profile["revision"],
                        "programs": list(profile["programs"]), "targets": len(targets),
                        "grids": profile["_grid_revisions"], "status": "valid"}, None)
    if args.command == "plan":
        snapshot = history.report(profile, targets, source, night - timedelta(days=1))
        result = plan(profile, targets, snapshot, args.start, args.end, available_bands=args.available_bands)
    else:
        result = history.report(profile, targets, source, args.as_of, args.since)
    result.update(profile_revision=profile["revision"], grid_revisions=profile["_grid_revisions"],
                  exposure_source=str(source), facility=profile["facility"], instrument_id=profile["instrument_id"],
                  request_revisions=[{k: t[k] for k in ("program", "target_id", "revision")} for t in registered])
    if args.command == "map":
        from .plot_sky_map import render
        output.parent.mkdir(parents=True, exist_ok=True)
        render(result, output, args.band)
        print(output)
        return
    if args.command == "plan":
        write_daily_pair((csv_path, png_path), result, profile, targets)
        result["daily_update"] = {"csv": str(csv_path), "png": str(png_path)}
    publish(result, output)


def main():
    try:
        run(arguments())
    except (ValueError, OSError, KeyError, TypeError, sqlite3.Error, ImportError) as exc:
        print(f"survey-strategy: {exc}", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
