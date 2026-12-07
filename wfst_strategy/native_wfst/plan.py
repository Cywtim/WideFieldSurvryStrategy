"""Generate WFST periods from observed history and publish a complete night in one step."""

import json
import os
import subprocess
import sys
from datetime import timedelta
from pathlib import Path
from tempfile import TemporaryDirectory

from .. import config
from ..period_io import _trial_destination, write_trial
from ..period_plan import _jsonable, _requests, evaluate_period_plan, report_unplaced
from ..period_temp import _visible_science, science_reservations
from ..location import earth_location
from ..planner import allocation_window
from ..publish_periods import publish
from .native_inputs import prepare_inputs, rotation_snapshot
from .optional_boundaries import ProjectBoundaries
from .time_reference import terrestrial_time
from .wf_balance import add_balance_projection


def _run_science(work, profile_path, night, start, end, args, wf_bands, dh_bands, gaps, spec, explicit_ids):
    """Run one native simulation with its own ephemeris, random seed, and scratch state."""
    request = dict(profile=str(profile_path.resolve()), night=night.isoformat(), start=start.isoformat(),
                   end=end.isoformat(), wf_bands=wf_bands, dh_bands=dh_bands, reserved_gaps=gaps, explicit_temp_ids=explicit_ids,
                   monthly_visit_guard=getattr(args, "_monthly_visit_guard", False),
                   pair_retry_margin=getattr(args, "_pair_retry_margin", 0),
                   constraints={key: spec[key] for key in ("period_limits", "instrument") if key in spec},
                   overrides=json.loads(args.recipe.read_text(encoding="utf-8")) if args.recipe else {})
    (work / "settings.json").write_text(json.dumps(request), encoding="utf-8")
    env = os.environ.copy()
    package_root = str(Path(__file__).resolve().parents[2])
    env["PYTHONPATH"] = os.pathsep.join(filter(None, (package_root, env.get("PYTHONPATH"))))
    env["MPLBACKEND"] = "Agg"
    logfile = work / "science.log"
    with logfile.open("w", encoding="utf-8") as log:
        process = subprocess.run([sys.executable, "-m", "wfst_strategy.native_wfst.worker"],
                                 cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT)
    if process.returncode:
        lines = logfile.read_text(encoding="utf-8", errors="replace").splitlines()
        raise ValueError("WFST period generation failed\n" + "\n".join(lines[-16:]))
    return json.loads((work / "periods.json").read_text(encoding="utf-8"))


def generate_night(args, profile, targets):
    """Create a new dated publication or a separate trial from telescope-owned inputs."""
    with terrestrial_time():
        from .wf_guard import guarded_generate
        return guarded_generate(args, profile, targets, _generate)


def _generate(args, profile, targets):
    if not profile.get("native", {}).get("recipe"):
        raise ValueError("plan-night requires a WFST native recipe in the profile. Use plan for a generic survey.")
    night, start, end = allocation_window(profile, args.start, args.end, args.night)
    root = Path(profile["_root"])
    obs = root / "obs"
    official = args.output_dir is None
    dest = obs / night.strftime("%y%m%d") if official else args.output_dir.resolve()
    if dest.exists():
        raise ValueError(f"Destination already exists: {dest}. Choose a new --output-dir for a trial.")
    spec = json.loads(args.spec.read_text(encoding="utf-8")) if args.spec else {}
    if not isinstance(spec, dict) or spec.get("period_kinds", {}) != {}:
        raise ValueError("Fresh nights determine period kinds from the generated science schedule")
    bands = spec.get("science_bands", {})
    if not isinstance(bands, dict) or set(bands) - {"WF", "DH"}:
        raise ValueError("science_bands may specify WF and DH filter lists")
    wf_bands = args.wf_bands if args.wf_bands is not None else bands.get("WF")
    dh_bands = args.dh_bands if args.dh_bands is not None else bands.get("DH")
    for kind, chosen in (("WF", wf_bands), ("DH", dh_bands)):
        if kind in bands and chosen != bands[kind]:
            raise ValueError(f"Conflicting {kind} filters in --spec and command line")
    requests = _requests(profile, targets, args.temp or [], spec.get("requests", []), allow_empty=True)
    explicit_ids = [request["target_id"] for request in requests]
    with TemporaryDirectory(prefix="wfst-night-") as scratch:
        work = Path(scratch)
        if not official:
            _trial_destination(dest, work, obs)

        def candidate(directory, gaps, trailing=0):
            directory.mkdir()
            data = directory / "data"
            prepare_inputs(profile, night, data)
            science_end = end - timedelta(seconds=trailing)
            native = _run_science(directory, args.profile, night, start, science_end, args,
                                  wf_bands, dh_bands, gaps, spec, explicit_ids)
            scratch_profile = dict(profile, _root=directory)
            reference = config.daily_plot_reference(profile)
            if isinstance(reference, Path):
                scratch_profile["daily_plot_reference"] = str(reference.resolve())
            indexed = publish(scratch_profile, targets, night, directory / native["merged"], None,
                              [directory / filename for filename in native["periods"]])
            source = {"generated_by": "native_wfst", "history_before": night.isoformat()}
            loaded, result, reports = evaluate_period_plan(
                profile, targets, night, start, end, spec, args.temp or [], indexed, source, generated=True,
                resolved_requests=requests, optional_temp=native["settings"].get("optional_temp", []),
            )
            reports["night-plan.json"] = dict(engine="native_wfst", night=night.isoformat(), project=profile["project"],
                                               profile_revision=profile["revision"], group_versions=profile["native"]["group_versions"],
                                               history_before=night.isoformat(), start_utc=start.isoformat(), end_utc=end.isoformat(),
                                               science_end_utc=science_end.isoformat(), reserved_boundary_seconds=gaps, trailing_reserve_seconds=trailing,
                                               **native["settings"])
            reports["rotation.json"] = rotation_snapshot(profile, night, data)
            return loaded, result, reports

        selected = candidate(work / "full", {})
        initial_report = selected[2]["comparison.json"]
        if selected[1]["unplaced"]:
            periods = selected[0]["periods"]
            settings = selected[2]["trial-input.json"]
            proposals = []
            gaps = science_reservations(periods, settings["requests"], profile, start, end, settings["instrument"],
                                        diagnostics=proposals)
            trailing = gaps.pop(len(periods), 0)
            if (gaps or trailing) and sum(gaps.values()) + trailing < (end - start).total_seconds():
                try:
                    revised = candidate(work / "reserved", gaps, trailing)
                except ValueError as exc:
                    initial_report["reserve_attempt"] = {"gaps": gaps, "trailing": trailing, "error": str(exc)}
                else:
                    first_ids = {r["target_id"] for r in selected[1]["unplaced"]}
                    next_ids = {r["target_id"] for r in revised[1]["unplaced"]}
                    if next_ids < first_ids:
                        selected = revised
                        selected[2]["comparison.json"]["science_without_temp_reserve"] = initial_report["baseline"]
                    else:
                        initial_report["reserve_attempt"] = {"gaps": gaps, "trailing": trailing,
                                                             "diagnostics": revised[1]["diagnostics"]}
            selected[2]["comparison.json"]["reservation_proposals"] = {
                "source": initial_report["source"], "diagnostics": _jsonable(proposals)
            }
        effective = selected[2]["trial-input.json"]
        optional = ProjectBoundaries(profile, start, end, effective["instrument"], effective["period_limits"])
        ex_names = {t["log_name"] for t in targets if t.get("log_name") and
                    profile["programs"][t["program"]]["kind"] == "recurring"}
        location = earth_location(config.telescope_site(profile))

        def visibility_issues(candidate):
            samples = []
            for period in candidate[1]["periods"]:
                for row in period["rows"]:
                    kind = "EX" if row["object_name"] in ex_names else period["kind"]
                    samples.append((dict(id=period["id"], **effective["period_limits"].get(kind, {})), row))
            failures = []
            _visible_science(samples, location, effective["instrument"], failures)
            return failures

        def fulfilled(candidate):
            return sum(v["status"] in {"scheduled", "covered_by_science"}
                       for target in candidate[2]["night-plan.json"]["optional_temp"] for v in target["bands"].values())

        # Fill existing gaps, then buy only the marginal time required by remaining visible visits.
        # Every accepted regeneration must improve coverage and pass full shutter checks.
        optional.apply(selected)
        iteration = 0
        while extra := optional.apply(selected, measure=True):
            plan = selected[2]["night-plan.json"]
            gaps = dict(plan["reserved_boundary_seconds"])
            trailing = plan["trailing_reserve_seconds"] + extra.pop(len(selected[0]["periods"]), 0)
            for boundary, seconds in extra.items():
                gaps[boundary] = gaps.get(boundary, 0) + seconds
            if sum(gaps.values()) + trailing >= (end - start).total_seconds():
                break
            iteration += 1
            try:
                revised = candidate(work / f"optional-{iteration}", gaps, trailing)
            except ValueError as exc:
                selected[2]["comparison.json"]["optional_reservation_error"] = str(exc)
                break
            optional.apply(revised)
            first_missing = {r["target_id"] for r in selected[1]["unplaced"]}
            revised_missing = {r["target_id"] for r in revised[1]["unplaced"]}
            if not revised_missing <= first_missing or fulfilled(revised) <= fulfilled(selected) or visibility_issues(revised):
                break
            selected = revised
        loaded, result, reports = selected
        add_balance_projection(profile, reports["night-plan.json"], result["periods"])
        issues = visibility_issues(selected)
        comparison = reports["comparison.json"]
        comparison["visibility_violations"] = issues
        if issues:
            comparison["status"] = "partial"
            if official:
                first = issues[0]
                raise ValueError(f"{len(issues)} exposures exceed visibility limits, including {first}. "
                                 "Use --output-dir to inspect the trial.")
        if official and result["unplaced"]:
            report_unplaced(result)
            raise ValueError("Use --output-dir to review the partial trial before publication")
        dest.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(prefix=".wfst-publication-", dir=dest.parent) as publication:
            stage = Path(publication) / "night"
            write_trial(stage, night, profile, loaded, result, reports=reports,
                        plot_status=getattr(args, "_plot_status", "Scheduled" if official else "Trial"))
            if dest.exists():
                raise ValueError(f"Destination already exists: {dest}")
            stage.rename(dest)
        report_unplaced(result)
    return dest
