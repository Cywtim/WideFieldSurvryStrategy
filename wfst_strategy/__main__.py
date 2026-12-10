"""Command-line entry points for the survey strategy skill."""
import argparse
import json
import os
import sqlite3
import sys
import tempfile
from datetime import date, timedelta
from pathlib import Path

from . import __version__, config, history, requests


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=__version__)
    parser.add_argument("--profile", required=True, type=Path, help="Path to this project's JSON profile")
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("validate", help="Check profiles, catalog references and normalized log")
    logs = sub.add_parser("logs", help="Update observed history from a native telescope night file")
    log_actions = logs.add_subparsers(dest="action", required=True)
    ingest = log_actions.add_parser("update", help="Archive and import one night's observations")
    ingest.add_argument("file", type=Path)
    ingest.add_argument("--replace", action="store_true", help="Replace a changed archived night file")
    for command in ("report", "map", "plan"):
        job = sub.add_parser(command)
        job.add_argument("--exposures", type=Path, help="Override normalized CSV for this run")
        if command == "plan":
            job.add_argument("--available-bands", nargs="+", help="Filters available in this allocation")
            job.description = "Draft the allocation and save its daily CSV and sky map under obs/YYMMDD/ beside the profile."
            job.add_argument("--night", type=date.fromisoformat,
                             help="Local observing-night date (default with no bounds: today's date at the site)")
            job.add_argument("--start", type=config.instant, help="Override the solar start (ISO timestamp with offset)")
            job.add_argument("--end", type=config.instant, help="Override the solar end (ISO timestamp with offset)")
        else:
            job.add_argument("--as-of", required=True, type=date.fromisoformat, help="Inclusive observing night")
            job.add_argument("--since", type=date.fromisoformat)
        if command == "map":
            job.add_argument("--band")
        job.add_argument("--output", type=Path, required=(command == "map"))
    review = sub.add_parser("review-single-pass", help="Compare one-band WF passes for a nominated group and window")
    review.add_argument("--night", required=True, type=date.fromisoformat)
    review.add_argument("--start", required=True, type=config.instant, help="Window start with UTC offset")
    review.add_argument("--end", required=True, type=config.instant, help="Window end with UTC offset")
    review.add_argument("--group", required=True, help="Group ID on the active WF grid")
    review.add_argument("--bands", required=True, nargs="+", help="Available WF filters in tie-break order")
    review.add_argument("--max-fields", type=int, help="Maximum distinct fields to review in one pass")
    review.add_argument("--baseline", type=Path, help="Indexed schedule for the same observing night")
    native = sub.add_parser("plan-night", help="Generate fresh WFST science periods from grid and observed history")
    native.add_argument("--night", required=True, type=date.fromisoformat, help="Local evening date")
    native.add_argument("--start", type=config.instant, help="Override solar dusk (timestamp with offset)")
    native.add_argument("--end", type=config.instant, help="Override solar dawn (timestamp with offset)")
    native.add_argument("--wf-bands", nargs="+", metavar="BAND")
    native.add_argument("--dh-bands", nargs="+", metavar="BAND")
    native.add_argument("--recipe", type=Path, help="JSON overrides to the native nightly recipe")
    native.add_argument("--spec", type=Path, help="JSON with independent temp requests and timing constraints")
    native.add_argument("--temp", nargs="+", metavar="ID", help="Registered temporary request IDs")
    native.add_argument("--output-dir", type=Path, help="New trial directory; default publishes a new obs/YYMMDD")
    periods = sub.add_parser("plan-periods", help="Place independent temp requests at observing-period boundaries")
    periods.add_argument("--night", required=True, type=date.fromisoformat, help="Local observing-night date")
    inputs = periods.add_mutually_exclusive_group()
    inputs.add_argument("--period-dir", type=Path, help="Indexed source night (default: profile's obs/YYMMDD)")
    inputs.add_argument("--native-csv", type=Path, help="Finalized full-night CSV from an unpublished native run")
    periods.add_argument("--native-period-csv", nargs="+", type=Path, help="That run's numbered native period CSVs")
    periods.add_argument("--spec", type=Path, help="JSON with requests and optional timing, grouping and band settings")
    periods.add_argument("--temp", nargs="+", metavar="ID", help="Select active temp request IDs from this project")
    periods.add_argument("--start", type=config.instant, help="Override the solar start (timestamp with offset)")
    periods.add_argument("--end", type=config.instant, help="Override the solar end (timestamp with offset)")
    periods.add_argument("--output-dir", type=Path, required=True, help="New trial directory, separate from the source night")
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
            cmd.add_argument("--placement", choices=["auto"],
                             help="Select a period boundary using the neighboring pointings (default: auto)")
            cmd.add_argument("--seconds", type=float)
            cmd.add_argument("--count", type=int)
            order = cmd.add_mutually_exclusive_group()
            order.add_argument("--ordered-bands", dest="ordered", action="store_true", default=None)
            order.add_argument("--any-band-order", dest="ordered", action="store_false", default=None)
            splitting = cmd.add_mutually_exclusive_group()
            splitting.add_argument("--keep-together", dest="allow_split", action="store_false", default=None)
            splitting.add_argument("--allow-split", dest="allow_split", action="store_true", default=None)
            gaps = cmd.add_mutually_exclusive_group()
            gaps.add_argument("--max-gap-seconds", type=float, help="Longest gap between bands in period mode")
            gaps.add_argument("--clear-max-gap", action="store_true")
            cmd.add_argument("--min-altitude-deg", type=float)
            cmd.add_argument("--max-altitude-deg", type=float)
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
    if args.command == "review-single-pass":
        from .native_wfst.single_pass import review_window
        return publish(review_window(profile, catalog, args.night, args.start, args.end, args.group, args.bands,
                                     baseline=args.baseline, max_fields=args.max_fields), None)
    if args.command == "temp" and args.action != "list":
        return publish(requests.change(profile, catalog, args), None)
    registered = requests.saved(profile)
    if args.command == "temp":
        return publish({"project": profile["project"], "requests": registered}, None)
    targets = catalog + registered
    keys = {(t["program"], t["target_id"]) for t in targets}
    if len(targets) != len(keys):
        raise ValueError("Catalog and stored requests contain the same program/target ID")
    if args.command == "plan-night":
        from .native_wfst.plan import generate_night
        print(generate_night(args, profile, targets))
        return
    if args.command == "plan-periods":
        from .period_plan import run_trial
        print(run_trial(args, profile, targets))
        return
    if args.command == "logs":
        from .nightly_update import update
        return publish(update(profile, targets, args.file, args.replace, profile_path=args.profile), None)
    source = getattr(args, "exposures", None) or profile["_root"] / profile["exposures"]
    output = getattr(args, "output", None)
    destinations = [output] if output else []
    if args.command == "plan":
        from .daily_update import daily_paths, write_daily_pair
        from .planner import allocation_window, plan

        night, start, end = allocation_window(profile, args.start, args.end, args.night)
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
        result = plan(profile, targets, snapshot, start, end, available_bands=args.available_bands)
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
