"""Plan and compare independent temporary visits against a native period schedule."""

from contextlib import ExitStack
from datetime import date, datetime
from hashlib import sha256
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from . import config
from .period_compare import compare
from .period_io import load_periods, write_trial
from .period_temp import schedule
from .planner import allocation_window


REQUEST_FIELDS = {
    "target_id", "ra_deg", "dec_deg", "bands", "exposure_seconds", "exposures_per_band",
    "window_start", "window_end", "priority", "ordered", "allow_split", "max_gap_seconds",
    "min_altitude_deg", "max_altitude_deg", "placement", "boundary_by_band",
}
INSTRUMENT_FIELDS = {
    "readout_seconds", "slew_seconds", "slew_rate_deg_per_second", "filter_change_seconds",
    "temp_overhead_seconds", "min_altitude_deg", "max_altitude_deg", "max_sun_altitude_deg",
    "min_moon_separation_deg",
}
LIMIT_FIELDS = {"min_altitude_deg", "max_altitude_deg", "min_moon_separation_deg"}


def _object(value, name):
    if not isinstance(value, dict):
        raise ValueError(f"{name} must be a JSON object")
    return value


def _settings(value, keys, name):
    _object(value, name)
    unknown = value.keys() - keys
    if unknown:
        raise ValueError(f"Unknown {name} setting: {', '.join(sorted(unknown))}")
    return value


def _requests(profile, targets, ids, specs, *, allow_empty=False):
    if not isinstance(specs, list):
        raise ValueError("requests must be a list")
    selected = []
    nightly = {}
    for row in specs:
        row = dict(_settings(row, REQUEST_FIELDS, "request"))
        target_id = row.get("target_id")
        if target_id in ids and row.keys() <= {"target_id", "placement", "boundary_by_band"}:
            if target_id in nightly:
                raise ValueError(f"Duplicate nightly settings for {target_id!r}")
            nightly[target_id] = row
        else:
            selected.append(row)
    for target_id in ids:
        matches = [t for t in targets if t["target_id"] == target_id and t.get("active", True)
                   and profile["programs"][t["program"]]["kind"].lower() == "temp"]
        if len(matches) != 1:
            raise ValueError(f"Expected one active temporary request with ID {target_id!r}")
        target = matches[0]
        effective = {**profile["programs"][target["program"]], **target, **target.get("recipe", {})}
        reusable = {key: value for key, value in effective.items()
                    if key in REQUEST_FIELDS and key != "boundary_by_band" and value != ""}
        selected.append({**reusable, **nightly.get(target_id, {})})
    if not selected and not allow_empty:
        raise ValueError("Supply a request in --spec or select a registered request with --temp")
    for row in selected:
        if not isinstance(row.get("target_id"), str) or not row["target_id"].strip():
            raise ValueError("A temp request needs a target_id")
        if row.setdefault("placement", "auto") != "auto":
            raise ValueError("Temporary request placement must be 'auto'")
        config.check_window(row)
        row["priority"] = config.numeric(row.get("priority", 0), "priority", -1000000, 1000000, integer=True)
    if len({row["target_id"] for row in selected}) != len(selected):
        raise ValueError("Each temporary request ID must be unique within the trial")
    return selected


def _apply_period_rules(periods, limits, bands):
    for kind, values in limits.items():
        _settings(values, LIMIT_FIELDS, f"{kind} limits")
        for field, limit in values.items():
            low, high = (0, 180) if field == "min_moon_separation_deg" else (-90, 90)
            config.numeric(limit, field, low, high)
        if values.get("min_altitude_deg", -90) > values.get("max_altitude_deg", 90):
            raise ValueError(f"Invalid altitude range for {kind}")
    for kind, filters in bands.items():
        if (not isinstance(filters, list) or not filters or
                not all(isinstance(b, str) and b.strip() for b in filters) or len(set(filters)) != len(filters)):
            raise ValueError(f"Expected distinct band names for {kind}")
        matching = [p for p in periods if p["kind"] == kind]
        if not matching:
            raise ValueError(f"No {kind} period in the supplied scaffold")
        used = {r["band"] for p in matching for r in p["rows"]}
        if used - set(filters):
            raise ValueError(f"{kind} scaffold contains disallowed filters: {sorted(used - set(filters))}. "
                             "Generate the native science periods with the requested filters first.")
    for period in periods:
        period.update({k: float(v) for k, v in limits.get(period["kind"], {}).items()})


def _jsonable(value):
    if isinstance(value, (date, datetime)):
        return value.isoformat()
    if isinstance(value, dict):
        return {k: _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    return value


def run_trial(args, profile, targets):
    night, start, end = allocation_window(profile, args.start, args.end, args.night)
    spec = json.loads(args.spec.read_text(encoding="utf-8")) if args.spec else {}
    if bool(args.native_csv) != bool(args.native_period_csv):
        raise ValueError("Use --native-csv and --native-period-csv together")
    with ExitStack() as stack:
        if args.native_csv:
            # Index the current native run in scratch. Its finalized CSV supplies commanded DH coordinates.
            from .publish_periods import publish
            temp_root = Path(stack.enter_context(TemporaryDirectory()))
            scratch_profile = dict(profile, _root=temp_root)
            reference = config.daily_plot_reference(profile)
            if isinstance(reference, Path):
                scratch_profile["daily_plot_reference"] = str(reference.resolve())
            directory = publish(scratch_profile, targets, night, args.native_csv, None, args.native_period_csv)
            source = {"full_night_csv": args.native_csv.name,
                      "native_period_csvs": [path.name for path in args.native_period_csv]}
        else:
            directory = (args.period_dir or profile["_root"] / "obs" / night.strftime("%y%m%d")).resolve()
            source = {"indexed_night": directory.name}
        loaded, result, reports = evaluate_period_plan(profile, targets, night, start, end, spec,
                                                       args.temp or [], directory, source)
        output = write_trial(args.output_dir, night, profile, loaded, result, reports=reports)
        report_unplaced(result)
        return output


def evaluate_period_plan(profile, targets, night, start, end, spec, temp_ids, directory, source,
                         *, generated=False, optional_temp=None, resolved_requests=None):
    _settings(spec, {"requests", "period_kinds", "science_bands", "instrument", "period_limits"}, "trial")
    defaults = _settings(profile.get("period_planning", {}), {"instrument", "period_limits"}, "period_planning")
    overrides = {**defaults.get("instrument", {}), **spec.get("instrument", {})}
    instrument = {"max_altitude_deg": 90, **profile["instrument"], **_settings(overrides, INSTRUMENT_FIELDS, "instrument")}
    limits = {kind: dict(values) for kind, values in _object(defaults.get("period_limits", {}), "period_limits").items()}
    for kind, values in _object(spec.get("period_limits", {}), "period_limits").items():
        limits[kind] = {**limits.get(kind, {}), **values}
    bands = _object(spec.get("science_bands", {}), "science_bands")
    kinds = {int(key): value for key, value in _object(spec.get("period_kinds", {}), "period_kinds").items()}
    if any(not isinstance(v, str) or not v.strip() for v in kinds.values()):
        raise ValueError("Give each period a nonempty kind name")
    requests = resolved_requests
    if requests is None:
        requests = _requests(profile, targets, temp_ids, spec.get("requests", []), allow_empty=generated)
    loaded = load_periods(directory, night, profile, targets, [r["target_id"] for r in requests],
                          period_programs=kinds, generated=generated, optional_temp=optional_temp)
    # Keep enough provenance to identify the exact operator-edited schedule used.
    source["full_night_sha256"] = sha256((directory / night.strftime("%y%m%d_daily_update.csv")).read_bytes()).hexdigest()
    source["index_sha256"] = sha256((directory / "index.csv").read_bytes()).hexdigest()
    _apply_period_rules(loaded["periods"], limits, bands)
    for period in loaded["periods"]:
        for row in period["rows"]:
            if row.get("optional_temp_id"):
                row["shutter_limits"] = limits.get("temp", {})
    if generated and loaded["removed"]:
        raise ValueError("A temporary request ID collides with a generated science target")
    result = schedule(loaded["periods"], requests, profile, start, end, instrument=instrument)
    report = compare(loaded, result, profile, start, end, instrument)
    report.update(status="partial" if result["unplaced"] else "complete", project=profile["project"], revision=profile["revision"], night=night.isoformat(),
                  source=source, start_utc=start.isoformat(), end_utc=end.isoformat(),
                  placements=_jsonable(result["placements"]), unplaced=result["unplaced"],
                  diagnostics=result["diagnostics"])
    settings = dict(requests=requests, period_kinds=kinds, science_bands=bands,
                    period_limits=limits, instrument={k: v for k, v in instrument.items() if k in INSTRUMENT_FIELDS})
    return loaded, result, {"trial-input.json": settings, "comparison.json": _jsonable(report)}


def report_unplaced(result):
    for row in result["unplaced"]:
        print(f"Unplaced temp {row['target_id']}: {row['reason']}", file=sys.stderr)
