"""Build a single-night greedy imaging draft against a frozen exposure history."""

from dataclasses import dataclass
from datetime import date, datetime, time, timedelta, timezone
from zoneinfo import ZoneInfo

from .config import instant, numeric, telescope_site
from .dither import commanded_position
from .history import observing_night
from .location import feasible_windows, solar_window


def _utc(stamp):
    if stamp.utcoffset() is None:
        raise ValueError("planning timestamps require a timezone offset")
    return stamp.astimezone(timezone.utc)


def allocation_window(profile, start=None, end=None, night=None):
    """Resolve the observing-night date and UTC allocation, preserving explicit endpoints."""
    zone = ZoneInfo(profile["timezone"])
    boundary = profile.get("night_boundary_hour", 12)
    if start is not None:
        start = _utc(start)
    if end is not None:
        end = _utc(end)
    first = observing_night(start, zone, boundary) if start else None
    last = observing_night(end - timedelta(microseconds=1), zone, boundary) if end else None
    night = night or first or last or datetime.now(zone).date()
    if any(label != night for label in (first, last) if label is not None):
        raise ValueError("allocation must be within one local observing night matching --night")

    if start is None or end is None:
        hour = time(hour=boundary)
        lower = datetime.combine(night, hour, zone).astimezone(timezone.utc)
        upper = datetime.combine(night + timedelta(days=1), hour, zone).astimezone(timezone.utc)
        altitude = profile.get("night_sun_altitude_deg", -19.0)
        dusk, dawn = solar_window(telescope_site(profile), lower, upper, altitude)
        start, end = start or dusk, end or dawn
    if end <= start:
        raise ValueError("allocation must end after its start within the selected observing night")
    return night, start, end


def _window_edge(target, name, default):
    value = target.get(name)
    return _utc(instant(value)) if value else default


def _day(text):
    return date.fromisoformat(text) if text else None


@dataclass
class Job:
    key: tuple
    bands: tuple
    seconds: float
    reason: str
    rank: tuple
    band_order: tuple = ()


def _jobs(target, policy, row, night, deadline, available):
    key = target["program"], str(target["target_id"])
    bands = policy["bands"]
    last_visit = _day(row["last_visit"])
    due_from = _day(row["due_from"])
    due_by = _day(row["due_by"])
    if not policy.get("cadence_nights") and last_visit:
        return [], "one-off visit already completed"

    due = not last_visit or (due_from is not None and night >= due_from)
    reason = "first recorded visit" if not last_visit else "revisit due"
    if due_by and night > due_by:
        reason = "overdue revisit"

    rank = (-policy["priority"], deadline, due_by or night)
    seconds = policy["exposure_seconds"]
    count = policy["exposures_per_band"]
    if policy["visit_rule"] == "sequence":
        if not due:
            return [], "outside revisit window"
        return [Job(key, tuple(b for b in bands for _ in range(count)), seconds, reason, rank)], None

    last_good = {b: _day(row["bands"].get(b, {}).get("last_good")) for b in bands}
    freshness = policy.get("freshness_nights")
    # A due visit can refresh bands that would otherwise expire before the
    # next eligible revisit, even when they are still fresh this evening.
    through = night
    if due and policy.get("cadence_nights"):
        through += timedelta(days=max(0, policy["cadence_nights"][0] - 1))
    needed = [b for b in bands if not last_good[b] or (
        freshness and (through - last_good[b]).days >= freshness)]
    allowed = [b for b in bands if b in available]
    if not freshness:
        needed = [(allowed or bands)[0]] if due else []
    if due and not needed:
        needed = [min(allowed or bands, key=lambda b: last_good[b] or date.min)]
    if due and allowed and not any(b in available for b in needed):
        needed.append(min(allowed, key=lambda b: last_good[b] or date.min))
    needed.sort(key=lambda b: last_good[b] or date.min)
    jobs = [Job(key, (b,) * count, seconds, reason if due else "band freshness due",
                rank, (last_good[b] or date.min, i)) for i, b in enumerate(needed)]
    return jobs, None if jobs else "revisit and filter coverage are current"


def _slot(job, intervals, cursor, last_key, last_filter, inst):
    """Return earliest feasible start of overhead and its exposure timeline."""
    setup = inst["slew_seconds"] if job.key != last_key else 0
    steps = []
    elapsed = setup
    band_before = last_filter
    for band in job.bands:
        if band != band_before:
            elapsed += inst["filter_change_seconds"]
        exp_start = elapsed
        elapsed += job.seconds
        steps.append((band, exp_start, elapsed))
        elapsed += inst["readout_seconds"]
        band_before = band

    duration = timedelta(seconds=elapsed)
    for lower, upper in intervals:
        start = max(cursor, lower)
        if start + duration <= upper:
            return start, steps, start + duration
    return None


def plan(profile, targets, history, start=None, end=None, available_bands=None, *, night=None):
    """Plan one allocation within one observing night. Times are offset-aware.

    Exposure history ends on the preceding observing night. Groups are labels.
    Higher numeric priority wins when jobs compete for the same start. A
    sequence must fit in full. Individual stale bands may be scheduled for
    any-band visits. Visibility is sampled at 60 s, including allocation ends.
    """
    night, start, end = allocation_window(profile, start, end, night)
    if history["project"] != profile["project"] or history["revision"] != profile["revision"]:
        raise ValueError("history and profile refer to different projects or revisions")
    if _day(history["as_of"]) != night - timedelta(days=1):
        raise ValueError("draft requires a report through the preceding observing night")

    instrument = dict(profile["instrument"])
    ranges = {"readout_seconds": (0, 86400), "filter_change_seconds": (0, 86400),
              "slew_seconds": (0, 86400), "min_altitude_deg": (-90, 90),
              "max_sun_altitude_deg": (-90, 90), "min_moon_separation_deg": (0, 180)}
    for name, bounds in ranges.items():
        instrument[name] = numeric(instrument[name], name, *bounds)
    site = telescope_site(profile)
    indexed = {(t["program"], str(t["target_id"])): t for t in targets}
    rows = {(r["program"], str(r["target_id"])): r for r in history["rows"]}
    supported = {b for p in profile["programs"].values() for b in p["bands"]}
    supported.update(b for target in targets for b in target.get("recipe", {}).get("bands", []))
    if isinstance(available_bands, str):
        raise ValueError("available_bands must be a list of filter names")
    available = supported if available_bands is None else set(available_bands)
    if available - supported:
        raise ValueError(f"Unknown filters in allocation: {sorted(available - supported)}")
    positions, target_windows, jobs = {}, {}, []
    deferred = []

    def defer(key, reason, bands=None):
        entry = {"program": key[0], "target_id": key[1], "reason": reason}
        if bands:
            entry["bands"] = list(dict.fromkeys(bands))
        deferred.append(entry)

    for key, target in indexed.items():
        if not target.get("active", True):
            defer(key, "inactive")
            continue
        if key not in rows:
            raise ValueError(f"missing history for {key[0]}/{key[1]}")
        lower = max(start, _window_edge(target, "window_start", start))
        upper = min(end, _window_edge(target, "window_end", end))
        if lower >= upper:
            defer(key, "outside target time window")
            continue
        policy = {**profile["programs"][key[0]], **target.get("recipe", {})}
        selected, reason = _jobs(target, policy, rows[key], night, upper, available)
        if reason:
            defer(key, reason)
            continue
        available_jobs = []
        unavailable = []
        for job in selected:
            missing = [b for b in job.bands if b not in available]
            if missing:
                unavailable.extend(missing)
            else:
                available_jobs.append(job)
        if unavailable:
            defer(key, "required band unavailable in allocation", unavailable)
        if not available_jobs:
            continue
        jobs.extend(available_jobs)
        positions[key] = commanded_position(target)
        target_windows[key] = (lower, upper)

    intervals = {}
    if positions:
        visible = feasible_windows(site, instrument, start, end, positions)
        for key, windows in visible.items():
            lower, upper = target_windows[key]
            intervals[key] = [(max(a, lower), min(b, upper)) for a, b in windows
                              if max(a, lower) < min(b, upper)]

    exposures = []
    visited = set()
    cursor, last_key, last_filter = start, None, None
    while jobs:
        best = None
        for index, job in enumerate(jobs):
            slot = _slot(job, intervals[job.key], cursor, last_key, last_filter, instrument)
            if slot is None:
                continue
            sort_key = slot[0], job.rank, job.key in visited, job.key, job.band_order
            if best is None or sort_key < best[0]:
                best = sort_key, index, slot
        if best is None:
            break
        _, index, (block_start, steps, cursor) = best
        job = jobs.pop(index)
        visited.add(job.key)
        target, position = indexed[job.key], positions[job.key]
        for band, offset, finish in steps:
            exposures.append({
                "program": job.key[0], "target_id": job.key[1],
                "group": target.get("group"), "grid": target.get("grid"),
                "band": band, "seconds": job.seconds, "reason": job.reason,
                "start_utc": (block_start + timedelta(seconds=offset)).isoformat(),
                "end_utc": (block_start + timedelta(seconds=finish)).isoformat(),
                "ra_deg": float(target["ra_deg"]), "dec_deg": float(target["dec_deg"]),
                "commanded_ra_deg": float(position.ra.deg),
                "commanded_dec_deg": float(position.dec.deg),
            })
        last_key, last_filter = job.key, job.bands[-1]

    remaining = {}
    for job in jobs:
        remaining.setdefault(job.key, []).extend(job.bands)
    for key, bands in remaining.items():
        reason = ("no sampled interval meets target, Sun, Moon and time-window constraints"
                  if not intervals[key] else "outstanding exposures exceed remaining feasible time")
        defer(key, reason, bands)

    provisional = any(not r.get("counts_complete", True) or
                      r.get("last_visit_confirmed_latest") is False for r in rows.values())
    return {
        "status": "draft", "project": profile["project"], "revision": profile["revision"],
        "site": site, "site_source": "profile" if profile.get("site") else "default_lenghu",
        "night": night.isoformat(), "history_as_of": history["as_of"],
        "incomplete_history": provisional, "visibility_sampling_seconds": 60,
        "start_utc": start.isoformat(), "end_utc": end.isoformat(),
        "available_bands": sorted(available),
        "exposures": exposures, "deferred": deferred,
    }
