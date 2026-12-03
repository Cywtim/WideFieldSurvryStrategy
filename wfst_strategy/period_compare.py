"""Compare an independent temp trial with the approved period sequence."""

from collections import Counter, defaultdict
from datetime import datetime, timedelta
from statistics import median
from zoneinfo import ZoneInfo

import astropy.units as u
from astropy.coordinates import AltAz, SkyCoord
from astropy.time import Time
from astropy.utils import iers

from .config import telescope_site
from .location import earth_location


def _close(row):
    return row["start"] + timedelta(seconds=row["seconds"])


def _local(stamp, zone):
    return (stamp + timedelta(microseconds=500)).astimezone(zone).isoformat(timespec="milliseconds")


def _round(value):
    return round(float(value), 3)


def _commands(rows):
    return SkyCoord([r["ra_deg"] for r in rows], [r["dec_deg"] for r in rows], unit=u.deg)


def _temp_details(selected, site, zone):
    if not selected:
        return []
    rows = [r for r, _, _, _ in selected]
    coordinates = _commands(rows)
    with iers.conf.set_temp("auto_download", False), iers.conf.set_temp("auto_max_age", None):
        def altitude(times):
            frame = AltAz(location=site, obstime=Time(times), pressure=0 * u.hPa)
            return coordinates.transform_to(frame).alt.deg

        opens = altitude([r["start"] for r in rows])
        closes = altitude([_close(r) for r in rows])
    return [
        dict(target_id=r.get("optional_temp_id", r["target_id"]), object_name=r.get("object_name", r["target_id"]),
             band=r["band"], seconds=r["seconds"], period=p["id"], period_number=number,
             host_kind=p["kind"], row_in_period=row_index,
             origin="project_optional" if r.get("optional_temp_id") else "independent", open_local=_local(r["start"], zone), close_local=_local(_close(r), zone),
             open_altitude_deg=_round(a), close_altitude_deg=_round(b))
        for (r, p, number, row_index), a, b in zip(selected, opens, closes)
    ]


def _summary(periods, removed_ids, start, end, site, zone, instrument):
    timeline, selected, period_list = [], [], []
    by_kind = defaultdict(Counter)
    for number, p in enumerate(periods):
        rows = p["rows"]
        for row_index, r in enumerate(rows):
            is_temp = r.get("optional_temp_id") or p["kind"].lower() == "temp" or r.get("source_row") in removed_ids
            by_kind["temp" if is_temp else p["kind"]][r["band"]] += 1
            if is_temp:
                selected.append((r, p, number, row_index))
        period_list.append(dict(id=p["id"], period_number=number, kind=p["kind"], exposures=len(rows),
                                bands=dict(Counter(r["band"] for r in rows))))
        timeline.extend(rows)

    changes = []
    overlaps = 0
    latest_close = None
    # CSV Julian dates rounded by a source tool can shift an edge by <1 ms.
    tolerance = .001
    for i, row in enumerate(timeline):
        if latest_close is not None and (latest_close - row["start"]).total_seconds() > tolerance:
            overlaps += 1
        latest_close = max(latest_close or _close(row), _close(row))
        if i and row["band"] != timeline[i-1]["band"]:
            changes.append((row["start"] - _close(timeline[i-1])).total_seconds())
    route = 0.
    if len(timeline) > 1:
        points = _commands(timeline)
        route = float(points[:-1].separation(points[1:]).deg.sum())
    first = min((r["start"] for r in timeline), default=None)
    last = latest_close
    return dict(
        exposures=len(timeline), bands=dict(Counter(r["band"] for r in timeline)),
        exposures_by_kind_and_band={k: dict(v) for k, v in by_kind.items()}, periods=period_list,
        temp=_temp_details(selected, site, zone), filter_changes=len(changes),
        minimum_changed_filter_gap_seconds=_round(min(changes)) if changes else None,
        short_filter_changes=sum(gap < instrument["filter_change_seconds"] - tolerance for gap in changes),
        overlapping_exposures=overlaps, summed_pointing_separation_deg=_round(route),
        first_open_local=_local(first, zone) if first else None,
        last_close_local=_local(last, zone) if last else None,
        seconds_before_allocation_end=_round((end-last).total_seconds()) if last else None,
        outside_allocation=sum((start-r["start"]).total_seconds() > tolerance or
                               (_close(r)-end).total_seconds() > tolerance for r in timeline),
    )


def _science_changes(original_periods, trial_periods, removed_ids):
    originals = [r for p in original_periods for r in p["rows"] if r["source_row"] not in removed_ids]
    actual = [r for p in trial_periods for r in p["rows"] if r.get("source_row") is not None]
    expected_ids = [r["source_row"] for r in originals]
    result_ids = [r["source_row"] for r in actual]
    count_original, count_actual = Counter(expected_ids), Counter(result_ids)
    fields = ("target_id", "band", "seconds", "ra_deg", "dec_deg")
    lookup = {r["source_row"]: r for r in actual}
    per_period = []
    by_source = {r["source_row"]: r for r in originals}
    changed_commands = sorted({r["source_row"] for r in actual if r["source_row"] in by_source
                               and any(r[k] != by_source[r["source_row"]][k] for k in fields)})
    for p in original_periods:
        shifts = []
        for r in p["rows"]:
            src = r["source_row"]
            if src in removed_ids or src not in lookup:
                continue
            current = lookup[src]
            shifts.append((current["start"] - r["start"]).total_seconds())
        if shifts:
            per_period.append(dict(source_period=p["id"], kind=p["kind"], retained=len(shifts),
                                   shifted=sum(abs(s) > .001 for s in shifts), first_shift_seconds=_round(shifts[0]),
                                   last_shift_seconds=_round(shifts[-1]), min_shift_seconds=_round(min(shifts)),
                                   median_shift_seconds=_round(median(shifts)), max_shift_seconds=_round(max(shifts)),
                                   max_absolute_shift_seconds=_round(max(abs(s) for s in shifts))))
    return dict(expected=len(originals), actual=len(actual), same_order_and_count=expected_ids == result_ids,
                missing_source_rows=sorted((count_original - count_actual).elements()),
                extra_source_rows=sorted((count_actual - count_original).elements()),
                changed_command_source_rows=changed_commands, per_period=per_period)


def _temp_differences(baseline, trial):
    """Match repeats by native object, filter and occurrence within that filter."""
    previous = defaultdict(list)
    for visit in baseline:
        previous[visit["object_name"], visit["band"]].append(visit)
    seen = Counter()
    changes = []
    for visit in trial:
        key = visit["object_name"], visit["band"]
        i = seen[key]
        seen[key] += 1
        if i >= len(previous[key]):
            continue
        old = previous[key][i]
        shift = datetime.fromisoformat(visit["open_local"]) - datetime.fromisoformat(old["open_local"])
        changes.append(dict(object_name=key[0], band=key[1], occurrence=i+1, start_shift_seconds=_round(shift.total_seconds()),
                            open_altitude_change_deg=_round(visit["open_altitude_deg"] - old["open_altitude_deg"])))
    return changes


def compare(loaded, result, profile, start, end, instrument):
    """Compare commands, acquisition times, geometric visibility and sequence overhead."""
    zone = ZoneInfo(profile["timezone"])
    site = earth_location(telescope_site(profile))
    removed = {r["source_row"] for r in loaded["removed"]}
    original, trial = loaded["original_periods"], result["periods"]
    baseline = _summary(original, removed, start, end, site, zone, instrument)
    after = _summary(trial, set(), start, end, site, zone, instrument)
    delta = {k: _round(after[k] - baseline[k]) for k in
             ("exposures", "filter_changes", "summed_pointing_separation_deg", "overlapping_exposures")}
    if baseline["last_close_local"] and after["last_close_local"]:
        delta["last_close_seconds"] = _round(baseline["seconds_before_allocation_end"] -
                                             after["seconds_before_allocation_end"])
    return dict(timezone=profile["timezone"], allocation_start_local=_local(start, zone),
                allocation_end_local=_local(end, zone), baseline=baseline, trial=after,
                trial_minus_baseline=delta, matched_temp_changes=_temp_differences(baseline["temp"], after["temp"]),
                retained_science=_science_changes(original, trial, removed))
