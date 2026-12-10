"""Select WF filters from quality-accepted visits and track group coverage."""

from collections import Counter
from datetime import date, timedelta
from math import fsum
from pathlib import Path
import re

from .. import config
from ..history import _load
from .native_inputs import _grid, _group_members, _read_matrix


def _accepted_visits(profile, targets, events, members, bands, outgoing, last):
    """Count each active pointing once per band and local night, across catalog aliases."""
    if targets is None:
        if "_profile_path" not in profile:
            raise ValueError("Supply resolved targets or a profile loaded with config.load for WF balance")
        _, targets = config.load(profile["_profile_path"])
    if events is None:
        ledger = Path(profile["_root"]) / profile["exposures"]
        events, _ = _load(profile, targets, ledger, last)
    grid = profile["programs"]["WF"]["grid"]
    grid_targets = [t for t in targets if t["program"] == "WF" and t.get("grid") == grid
                    and t.get("field_id") in members]
    active = {t["field_id"] for t in grid_targets if t.get("active", True)}
    distinct = set()
    for target in grid_targets:
        field = target["field_id"]
        if field not in active:
            continue
        for day, band, _, quality, _ in events.get(("WF", str(target["target_id"])), ()):
            if outgoing <= day <= last and band in bands and quality == "accepted":
                distinct.add((field, band, day))
    return distinct


def monthly_constraint_mode(policy):
    """Explicit modes win; legacy guard booleans remain compatible."""
    mode = policy.get("monthly_constraint_mode")
    if mode is None:
        mode = ("hard" if policy["monthly_gap_guard"] else "soft") if "monthly_gap_guard" in policy else "soft"
    if mode not in ("hard", "soft"):
        raise ValueError("wf_balance monthly_constraint_mode must be hard or soft")
    return mode


def rolling_balance(profile, night, policy, requested, selection_source, *, targets=None, history_events=None, eligible_fields=None):
    """Select by distinct accepted field-nights; group matrices still rank science groups."""
    fields = {"bands", "bands_per_night", "window_nights"}
    if not isinstance(policy, dict) or not fields <= set(policy) or set(policy) - fields - {"recent_weight", "monthly_gap_guard", "same_night_pair_bands", "nightly_balance", "monthly_constraint_mode"}:
        raise ValueError(f"wf_balance requires {sorted(fields)}")
    bands = policy["bands"]
    allowed = profile["programs"]["WF"]["bands"]
    if (not isinstance(bands, list) or not bands or any(b not in allowed for b in bands)
            or len(set(bands)) != len(bands)):
        raise ValueError(f"wf_balance bands must be distinct members of {allowed}")
    count, window = policy["bands_per_night"], policy["window_nights"]
    if type(count) is not int or not 1 <= count <= len(bands):
        raise ValueError("wf_balance bands_per_night must be a positive integer within the band pool")
    if type(window) is not int or not 1 <= window < night.toordinal():
        raise ValueError("wf_balance window_nights must be a positive integer within the calendar")

    if type(policy.get("monthly_gap_guard", True)) is not bool:
        raise ValueError("wf_balance monthly_gap_guard must be true or false")
    if type(policy.get("nightly_balance", True)) is not bool:
        raise ValueError("wf_balance nightly_balance must be true or false")
    mode = monthly_constraint_mode(policy)
    pair = policy.get("same_night_pair_bands", [])
    if (not isinstance(pair, list) or len(pair) not in (0, 2) or len(set(pair)) != len(pair)
            or any(b not in bands for b in pair)):
        raise ValueError("wf_balance same_night_pair_bands must be empty or two distinct bands in the pool")
    weight = policy.get("recent_weight", 0.75)
    if isinstance(weight, bool) or not isinstance(weight, (int, float)) or not 0 <= weight <= 1:
        raise ValueError("wf_balance recent_weight must be between zero and one")
    root = Path(profile["_root"])
    grid = _grid(profile, "WF")
    members = _group_members(root, grid)
    sizes = Counter(members.values())
    if not sizes:
        raise ValueError("wf_balance requires a nonempty WF group layout")
    directory = (root / profile["exposures"]).parent / "groups" / grid["group_version"]
    outgoing, last = night - timedelta(days=window), night - timedelta(days=1)
    first = outgoing + timedelta(days=1)
    complete = {date.fromisoformat(value) for value in profile.get("complete_nights", [])}

    def history_metadata(start):
        return dict(history_nights=(night - start).days, nights_in_summary={}, missing_summary_nights={},
                    confirmed_complete_nights=sum(start <= day <= last for day in complete), band_mean_coverage={})

    retained = history_metadata(first)
    previous = history_metadata(outgoing)
    group_coverage = {g: {} for g in sorted(sizes)}
    field_count = sum(sizes.values())
    for band in bands:
        rows, dates = _read_matrix(directory, band, set(sizes), night, last)
        for start, stats in ((first, retained), (outgoing, previous)):
            days_present = sum(start <= day <= last for day in dates)
            stats["nights_in_summary"][band] = days_present
            stats["missing_summary_nights"][band] = stats["history_nights"] - days_present
        for group, history in rows.items():
            group_coverage[group][band] = fsum(min(float(value), 1.0) for day, value in history.items()
                                              if first <= day <= last)
        retained_total = fsum(sizes[g] * group_coverage[g][band] for g in sizes)
        outgoing_total = fsum(sizes[g] * min(float(rows[g].get(outgoing, 0)), 1.0) for g in sizes)
        retained["band_mean_coverage"][band] = retained_total / field_count
        previous["band_mean_coverage"][band] = (retained_total + outgoing_total) / field_count

    visits = _accepted_visits(profile, targets, history_events, members, bands, outgoing, last)
    previous_counts = Counter(band for _, band, _ in visits)
    retained_counts = Counter()
    retained_fields = {b: set() for b in bands}
    for field, band, day in visits:
        if day > outgoing:
            retained_counts[band] += 1
            retained_fields[band].add(field)
    previous["accepted_field_nights_by_band"] = {b: previous_counts[b] for b in bands}
    retained["accepted_field_nights_by_band"] = {b: retained_counts[b] for b in bands}
    # With one night in the window every retained total is zero. Stable sorting preserves the policy order.
    selected = sorted(bands, key=retained["accepted_field_nights_by_band"].get)[:count] if requested is None else list(requested)
    recent = None
    limits = profile["programs"]["WF"].get("cadence_nights")
    if limits:
        from .wf_selection import recent_demand
        if targets is None:
            _, targets = config.load(profile["_profile_path"])
        active = {str(t["field_id"]) for t in targets if t["program"] == "WF"
                  and t.get("grid") == profile["programs"]["WF"]["grid"] and t.get("active", True)}
        eligible = active if eligible_fields is None else active.intersection(map(str, eligible_fields))
        all_visits = _accepted_visits(profile, targets, history_events, members, bands, date.min, last)
        recent = recent_demand(all_visits, eligible, bands, night, limits,
                               retained["accepted_field_nights_by_band"], weight)
        recent["visibility_screened"] = eligible_fields is not None
        if requested is None:
            selected = recent["ranked_bands"][:count]
    return dict(monthly_constraint_mode=mode, nightly_balance_enabled=policy.get("nightly_balance", True), recent_revisit=recent, same_night_pair_bands=pair, window_nights=window, window_start=first.isoformat(), window_end=night.isoformat(),
                history_through=last.isoformat(), **retained,
                previous_window=dict(window_start=outgoing.isoformat(), window_end=last.isoformat(), **previous),
                bands=bands, bands_per_night=count, selected_bands=selected,
                selection_source="revisit_and_monthly_history" if recent and requested is None else selection_source,
                selection_metric="recent_revisit_and_monthly_balance" if recent else "accepted_field_nights_by_band",
                visit_unit="One accepted WF visit per active grid field, filter and local observing night.",
                group_version=grid["group_version"], field_count=field_count,
                coverage_unit="Sum of nightly group coverage fractions capped at one per group and band per night. "
                              "Band means are weighted by group size.",
                retained_field_ids_by_band={b: sorted(ids) for b, ids in retained_fields.items()},
                group_coverage=group_coverage)


def ordinary_wf_visits(periods):
    """Yield (field ID, filter) for ordered, ordinary WF commands only."""
    for period in periods:
        if period["kind"] == "temp":
            continue
        for row in period["rows"]:
            if row.get("program") != "WF":
                continue
            name = row["object_name"]
            match = re.fullmatch(r"WF(\d+)sci(?:-\d+)?", name)
            if not match:
                raise ValueError(f"WF science command {name!r} has no field in the active group layout")
            yield match[1], row["band"]


def add_balance_projection(profile, night_plan, periods):
    """Add final WF science exposure counts and capped rolling coverage to a monthly night plan."""
    balance = night_plan.get("wf_balance")
    if not balance:
        return
    members = _group_members(Path(profile["_root"]), _grid(profile, "WF"))
    sizes = Counter(members.values())
    history = {int(group): coverage for group, coverage in balance["group_coverage"].items()}
    bands = balance["bands"]
    planned = Counter()
    planned_fields = {band: set() for band in bands}
    exposure_counts = dict.fromkeys(bands, 0)
    for field, band in ordinary_wf_visits(periods):
        if field not in members:
            raise ValueError(f"WF science command for field {field} has no field in the active group layout")
        exposure_counts[band] = exposure_counts.get(band, 0) + 1
        planned[members[field], band] += 1
        if band in planned_fields:
            planned_fields[band].add(field)

    if balance.get("recent_revisit"):
        night = date.fromisoformat(night_plan["night"])
        from .wf_selection import project_revisit
        _, targets = config.load(profile["_profile_path"])
        visits = _accepted_visits(profile, targets, None, members, bands, date.min, night-timedelta(days=1))
        recent = balance["recent_revisit"]
        active = {str(t["field_id"]) for t in targets if t["program"] == "WF"
                  and t.get("grid") == profile["programs"]["WF"]["grid"] and t.get("active", True)}
        balance["revisit_projection"] = dict(
            assumption="All scheduled ordinary WF exposures pass quality checks; history is unchanged.",
            cadence_nights=recent["cadence_nights"],
            observable=project_revisit(visits, recent["eligible_field_ids"], bands, night,
                                      recent["cadence_nights"], planned_fields),
            all_active=project_revisit(visits, active, bands, night, recent["cadence_nights"], planned_fields))

    def summarize(counts):
        totals = dict.fromkeys(bands, 0.0)
        ranges = []
        for group, size in sizes.items():
            equivalents = {b: size * history[group][b] + min(size, counts[group, b]) for b in bands}
            for band, value in equivalents.items():
                totals[band] += value
            # A group's range in field-equivalents already includes its footprint weight.
            ranges.append(max(equivalents.values()) - min(equivalents.values()))
        return dict(field_equivalents_by_band=totals,
                    global_range_field_equivalents=max(totals.values()) - min(totals.values()),
                    weighted_mean_within_group_range=fsum(ranges) / sum(sizes.values()))

    balance["projection"] = dict(planned_wf_exposures=exposure_counts,
                                 retained_history=summarize(Counter()), if_executed=summarize(planned))
    if "accepted_field_nights_by_band" in balance:
        balance["projection"]["if_all_accepted_field_nights_by_band"] = {
            b: balance["accepted_field_nights_by_band"][b] + len(planned_fields[b]) for b in bands
        }
        previous_fields = balance["retained_field_ids_by_band"]
        before = set.intersection(*(set(previous_fields[b]) for b in bands))
        after = set.intersection(*(planned_fields[b].union(previous_fields[b]) for b in bands))
        balance["projection"]["all_band_completion"] = dict(
            bands=bands, retained_fields=len(before), if_all_accepted_fields=len(after),
            newly_completed_fields=len(after - before), newly_completed_field_ids=sorted(after - before),
        )

    pair = balance.get("same_night_pair_bands", [])
    if len(pair) == 2:
        shared = planned_fields[pair[0]] & planned_fields[pair[1]]
        union = planned_fields[pair[0]] | planned_fields[pair[1]]
        balance["projection"]["same_night_pairing"] = dict(
            bands=pair, shared_fields=len(shared), shared_field_ids=sorted(shared),
            union_fields=len(union), field_fraction=len(shared)/len(union) if union else 0,
            unit="Distinct ordinary WF field IDs scheduled in both filters this night, not sky area.")
