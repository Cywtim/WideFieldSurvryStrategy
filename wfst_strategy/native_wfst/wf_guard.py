"""Compare complete schedules with hard or soft monthly filter balance."""

from copy import copy
from itertools import combinations
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory


def monthly_range_check(balance):
    """Use distinct accepted field-nights, including the night's outgoing history."""
    def spread(counts):
        return max(counts.values()) - min(counts.values())
    retained = balance["accepted_field_nights_by_band"]
    previous = balance["previous_window"]["accepted_field_nights_by_band"]
    projected = balance["projection"]["if_all_accepted_field_nights_by_band"]
    cap = min(spread(retained), spread(previous))
    mode = balance.get("monthly_constraint_mode", "hard")
    return dict(mode=mode, enforced=mode == "hard", excess_over_reference=max(0, spread(projected)-cap), metric="max_minus_min_accepted_field_nights", retained_range=spread(retained),
                previous_30_night_range=spread(previous), maximum_allowed_range=cap,
                projected_range=spread(projected), passed=spread(projected) <= cap,
                assumption="All scheduled ordinary WF exposures pass quality checks. "
                           "The reference cap is enforced only in hard mode.")


def nightly_balance_metrics(balance, selected):
    """Count distinct ordinary WF visits, including zero-count selected filters."""
    history = balance["accepted_field_nights_by_band"]
    projected = balance["projection"]["if_all_accepted_field_nights_by_band"]
    visits = {b: projected[b] - history[b] for b in selected}
    check = monthly_range_check(balance)
    cap = check["maximum_allowed_range"]
    # A necessary bound from pairwise projected monthly count inequalities.
    lower = max(0, max(history[b] for b in selected) - min(history[b] for b in selected) - cap)
    hard_lower = lower
    if not check["enforced"]:
        lower = 0
    difference = max(visits.values()) - min(visits.values())
    return dict(enabled=balance.get("nightly_balance_enabled", True),
                unit="distinct ordinary WF field/filter/night visits",
                selected_bands=list(selected), visits_by_band=visits,
                range=difference, monthly_necessary_range_lower_bound=lower,
                hypothetical_hard_monthly_lower_bound=hard_lower,
                excess_over_monthly_lower_bound=difference-lower,
                note="The lower bound omits visibility, route and cadence restrictions; attainment is not guaranteed.")


def candidate_summary(plan, comparison):
    balance = plan["wf_balance"]
    check = monthly_range_check(balance)
    projection = balance["revisit_projection"]["observable"]
    recent = balance["recent_revisit"]["by_band"]
    deadlines = sum(recent[b]["deadline"] - row["deadline_unserved"] for b,row in projection.items())
    recovered = sum(row["recent_overdue_before"] - row["recent_overdue_remaining"] for row in projection.values())
    valid = not comparison.get("visibility_violations") and not comparison.get("unplaced")
    trial = comparison["trial"]
    valid = valid and not trial["overlapping_exposures"] and not trial["short_filter_changes"] and not trial["outside_allocation"]
    return dict(bands=plan["wf_bands"], monthly_range=check, feasible=bool(valid and (not check["enforced"] or check["passed"])),
                valid_schedule=bool(valid), nightly_balance=nightly_balance_metrics(balance, plan["wf_bands"]),
                deadline_visits_served=deadlines,
                recent_overdue_visits_served=recovered,
                critical_visits_served=deadlines+recovered,
                due_visits_served=sum(v["due_served"] for v in projection.values()),
                same_night_pair_fields=balance["projection"].get("same_night_pairing", {}).get("shared_fields", 0),
                planned_wf_exposures=balance["projection"]["planned_wf_exposures"],
                projected_field_nights=balance["projection"]["if_all_accepted_field_nights_by_band"])


def choose_candidate(rows):
    feasible = [i for i,row in enumerate(rows) if row.get("feasible")]
    if feasible:
        def ranking(i):
            row = rows[i]
            nightly = row.get("nightly_balance", {})
            gap = nightly.get("range", 0) if nightly.get("enabled", True) else 0
            pairs = row.get("same_night_pair_fields", 0)
            service = row["critical_visits_served"], row["due_visits_served"]
            tail = sum(row.get("planned_wf_exposures", {}).values()), -row["monthly_range"]["projected_range"]
            if row["monthly_range"].get("mode", "hard") == "soft":
                return (*service, -gap, pairs, *tail)
            return (service[0], pairs, service[1], -gap, *tail)
        return max(feasible, key=ranking)
    valid = [i for i,row in enumerate(rows) if row.get("valid_schedule")]
    if not valid:
        raise ValueError("No valid schedule among monthly-gap candidates")
    return min(valid, key=lambda i: (rows[i]["monthly_range"]["projected_range"], -rows[i]["critical_visits_served"]))


def guarded_generate(args, profile, targets, generate):
    """Run all configured filter sets, preserving fixed operator filter choices."""
    if not profile.get("native", {}).get("recipe"):
        return generate(args, profile, targets)
    recipe = json.loads((Path(profile["_root"])/profile["native"]["recipe"]).read_text())
    override = json.loads(args.recipe.read_text()) if args.recipe else {}
    spec = json.loads(args.spec.read_text()) if args.spec else {}
    if not isinstance(override, dict) or not isinstance(spec, dict):
        return generate(args, profile, targets)
    policy = override.get("wf_balance", recipe.get("wf_balance"))
    fixed = args.wf_bands is not None or "WF" in spec.get("science_bands", {}) or "wf_bands" in override
    if (not isinstance(policy, dict) or not policy
            or not profile["programs"]["WF"].get("cadence_nights")):
        return generate(args, profile, targets)
    from .wf_balance import monthly_constraint_mode
    mode = monthly_constraint_mode(policy)
    from ..planner import allocation_window
    from .night_config import build_options
    # Validate policy before enumerating combinations or allocating output.
    night, _, _ = allocation_window(profile, args.start, args.end, args.night)
    fixed_bands = (args.wf_bands if args.wf_bands is not None else
                   spec.get("science_bands", {}).get("WF", override.get("wf_bands")))
    build_options(profile, night, wf_bands=fixed_bands, overrides=override, targets=targets)
    destination = (Path(profile["_root"])/"obs"/night.strftime("%y%m%d") if args.output_dir is None
                   else args.output_dir.resolve())
    if destination.exists():
        raise ValueError(f"Destination already exists: {destination}")
    summaries, outputs = [], []
    with TemporaryDirectory(prefix="wfst-gap-guard-") as scratch:
        if args.output_dir is not None:
            from ..period_io import _trial_destination
            _trial_destination(destination, Path(scratch), Path(profile["_root"])/"obs")
        choices = [fixed_bands] if fixed else combinations(policy["bands"], policy["bands_per_night"])
        pair = set(policy.get("same_night_pair_bands", []))
        variants = [(bands, margin) for bands in choices for margin in
                    ((0, 1) if policy.get("nightly_balance", True) and len(pair) == 2 and pair == set(bands) else (0,))]
        for index, (bands, margin) in enumerate(variants):
            candidate = copy(args)
            candidate.wf_bands = list(bands)
            candidate._monthly_visit_guard = mode == "hard"
            candidate._pair_retry_margin = margin
            candidate.output_dir = Path(scratch)/str(index)
            candidate._plot_status = "Scheduled" if args.output_dir is None else "Trial"
            print(f"Monthly-gap candidate: {','.join(bands)}; retry margin: {margin}", flush=True)
            try:
                output = generate(candidate, profile, targets)
            except ValueError as exc:
                summaries.append(dict(bands=list(bands), feasible=False, valid_schedule=False, error=str(exc)))
                outputs.append(None)
                continue
            plan = json.loads((output/"night-plan.json").read_text())
            plan["wf_balance"]["monthly_constraint_mode"] = mode
            comparison = json.loads((output/"comparison.json").read_text())
            summaries.append(dict(candidate_summary(plan, comparison), pair_retry_margin=margin))
            outputs.append(output)
            print(json.dumps(summaries[-1]), flush=True)
        chosen = choose_candidate(summaries)
        review = dict(monthly_constraint_mode=mode, operator_fixed_bands=fixed, candidates=summaries, chosen_index=chosen, chosen_bands=summaries[chosen]["bands"],
                      passed=summaries[chosen]["feasible"],
                      ranking=(["visibility_timing_and_cooldown", "deadline_plus_recent_overdue_served", "due_served", "smaller_nightly_selected_band_range", "same_night_pair_fields", "more_wf_exposures", "smaller_monthly_gap"] if mode == "soft" else ["monthly_gap_does_not_grow", "deadline_plus_recent_overdue_served", "same_night_pair_fields", "due_served", "smaller_nightly_selected_band_range", "more_wf_exposures", "smaller_monthly_gap"]),
                      note="Schedules are compared at the configured band count. No cadence guarantee is implied.")
        if args.output_dir is None and not review["passed"]:
            raise ValueError("No schedule satisfies the monthly-gap constraint; use --output-dir to inspect a trial")
        output = outputs[chosen]
        plan = json.loads((output/"night-plan.json").read_text())
        plan["wf_balance"]["monthly_constraint_mode"] = mode
        plan["wf_balance"]["nightly_balance"] = summaries[chosen]["nightly_balance"]
        plan["wf_balance"]["monthly_gap_guard"] = review
        plan["wf_balance"]["selection_source"] = "complete_schedule_monthly_gap_guard"
        plan["wf_balance"]["selection_metric"] = "revisits_then_nightly_balance_and_pairs_then_soft_monthly" if mode == "soft" else "projected_monthly_range_then_served_revisits"
        (output/"night-plan.json").write_text(json.dumps(plan, indent=2)+"\n")
        (output/"balance-guard.json").write_text(json.dumps(review, indent=2)+"\n")
        if not review["passed"]:
            path = output/"comparison.json"
            comparison = json.loads(path.read_text())
            comparison["status"] = "partial"
            comparison["monthly_gap_conflict"] = review
            path.write_text(json.dumps(comparison, indent=2)+"\n")
        destination.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(prefix=".wfst-guard-publication-", dir=destination.parent) as publication:
            stage = Path(publication)/"night"
            shutil.copytree(output, stage)
            if destination.exists():
                raise ValueError(f"Destination already exists: {destination}")
            stage.rename(destination)
    return destination
