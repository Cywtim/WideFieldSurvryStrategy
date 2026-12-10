"""Review one-band WF recovery passes for a group and a proposed observing window."""

from collections import Counter
from datetime import date, timedelta
import json
from pathlib import Path

from .wf_cadence import load_cadence
from .wf_selection import observable_fields


def deferred_pass_fits(window, pass_minutes, max_delay_minutes):
    """Apply the native one-band time estimate after the group exceeds its altitude ceiling."""
    return (pass_minutes > 0 and not window["now_ok"] and window["usable_min"] >= pass_minutes
            and window["delay_min"] <= max_delay_minutes)


def rank_passes(cadence, survey_bands, fields_by_band, *, planned_fields=(), max_fields=None):
    """Rank mutually exclusive one-band passes over supplied visible field IDs.

    cadence.accepted contains the latest accepted night for each field/filter
    before the allocation. Planned fields are exclusions for this candidate
    only. The caller supplies the available filters in its preferred tie order.
    """
    if max_fields is not None and (type(max_fields) is not int or max_fields < 0):
        raise ValueError("max_fields must be a nonnegative integer")
    survey_bands = tuple(survey_bands)
    if not survey_bands or not fields_by_band or not set(fields_by_band) <= set(survey_bands):
        raise ValueError("Available bands must be a nonempty subset of the WF survey bands")

    by_band = {band: set(map(int, fields)) for band, fields in fields_by_band.items()}
    fields = set.union(*by_band.values())
    scheduled = fields & (set(map(int, planned_fields)) | {f for f, _ in cadence.committed})
    last_any = {}
    for field in fields:
        dates = [cadence.accepted[field, band] for band in survey_bands if (field, band) in cadence.accepted]
        if dates:
            last_any[field] = max(dates)
    if any(day >= cadence.night for day in last_any.values()):
        raise ValueError("Single-pass history must stop before the observing night")

    cutoff = cadence.night - timedelta(days=cadence.maximum)
    overdue = {field for field, day in last_any.items() if day < cutoff}
    remaining = overdue - scheduled
    choices = {}
    scores = {}
    for band, visible in by_band.items():
        def last_in_band(field):
            return cadence.accepted.get((field, band), date.min)

        ranked = sorted(remaining & visible, key=lambda f: (last_any[f], last_in_band(f), f))
        proposed = ranked[:max_fields]
        choices[band] = [
            dict(field_id=f, last_accepted=last_any[f].isoformat(), gap_nights=(cadence.night-last_any[f]).days,
                 last_accepted_in_band=(cadence.accepted[f, band].isoformat() if (f, band) in cadence.accepted else None))
            for f in proposed
        ]
        if proposed:
            # Compare all measured sky gaps first, then the filter gaps at tied sky ages.
            # Negative ordinals favor older dates. Missing filter history wins a filter tie.
            scores[band] = (tuple(-last_any[f].toordinal() for f in proposed),
                            tuple(-last_in_band(f).toordinal() for f in proposed))

    return dict(max_gap_nights=cadence.maximum, measured_overdue_field_ids=sorted(overdue),
                unknown_history_field_ids=sorted(fields-last_any.keys()),
                already_planned_overdue_field_ids=sorted(overdue & scheduled),
                preferred_band=max(scores, key=scores.get) if scores else None, alternatives=choices)


def review_window(profile, targets, night, start, end, group, bands, *, baseline=None, max_fields=None):
    """Screen nominal field centers in a nominated group without creating commands."""
    from ..planner import allocation_window
    from .night_config import _bands
    from .time_reference import terrestrial_time

    if "WF" not in profile["programs"] or not profile["programs"]["WF"].get("cadence_nights"):
        raise ValueError("The WF program needs a configured revisit interval")
    policy = profile["programs"]["WF"]
    bands = _bands(bands, "WF", profile)
    members = [t for t in targets if t["program"] == "WF" and t.get("grid") == policy["grid"]
               and t.get("active", True) and t.get("group") == str(group)]
    if not members:
        raise ValueError(f"No active WF fields in group {group}")

    with terrestrial_time():
        night, start, end = allocation_window(profile, start, end, night)
        visible = observable_fields(profile, members, start, end)
    fields_by_band = {
        band: {int(t["field_id"]) for t in members if t["field_id"] in visible
               and band in (t.get("recipe") or {}).get("bands", policy["bands"])}
        for band in bands
    }
    planned_fields = set()
    window_occupancy = None
    if baseline is not None:
        from ..period_io import load_periods
        from .wf_balance import ordinary_wf_visits

        metadata = Path(baseline) / "night-plan.json"
        if metadata.is_file():
            plan = json.loads(metadata.read_text(encoding="utf-8"))
            group_version = profile["grids"][policy["grid"]]["group_version"]
            if (plan["project"] != profile["project"] or plan["night"] != night.isoformat()
                    or plan["group_versions"]["WF"] != group_version):
                raise ValueError("Baseline night, project or WF group version differs from the review")
        periods = load_periods(baseline, night, profile, targets, [])["original_periods"]
        planned_fields = {int(field) for field, _ in ordinary_wf_visits(periods)}
        overlaps = Counter((row["program"], row["band"]) for period in periods for row in period["rows"]
                           if row["start"] < end and start < row["end"])
        window_occupancy = [dict(program=program, band=band, exposures=count)
                            for (program, band), count in sorted(overlaps.items())]
    cadence = load_cadence(profile, targets, night)
    review = rank_passes(cadence, policy["bands"], fields_by_band, planned_fields=planned_fields,
                         max_fields=max_fields)
    return dict(project=profile["project"], night=night.isoformat(), group=str(group),
                group_version=profile["grids"][policy["grid"]]["group_version"],
                history_through=(night-timedelta(days=1)).isoformat(), window=[start.isoformat(), end.isoformat()],
                baseline=str(baseline) if baseline is not None else None, window_occupancy=window_occupancy,
                active_fields=len({t["field_id"] for t in members}), visible_field_ids=sorted(map(int, visible)),
                scope="Nominal-center visibility and measured gaps. Each alternative uses one filter. "
                      "Capacity, commanded dithers and displaced visits require a full schedule trial.",
                **review)
