"""Count observed visits from one project's normalized exposure records."""

import csv
import math
from collections import Counter, defaultdict
from datetime import date, datetime, timedelta, timezone
from zoneinfo import ZoneInfo

from .config import instant


EXPOSURE_COLUMNS = (
    "exposure_id", "observed_at", "program", "target_id", "band", "seconds", "quality"
)


def observing_night(stamp, zone, boundary):
    """Return the local calendar date on which this observing night began."""
    local = stamp.astimezone(zone)
    return local.date() - timedelta(days=int(local.hour < boundary))


def _load(profile, targets, path, as_of):
    lookup = {(t["program"], str(t["target_id"])): t for t in targets}
    zone = ZoneInfo(profile["timezone"])
    boundary = profile.get("night_boundary_hour", 12)
    exposures = {}
    by_target = defaultdict(list)
    duplicates = 0
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        missing = set(EXPOSURE_COLUMNS) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"missing exposure columns: {', '.join(sorted(missing))}")
        for row in reader:
            try:
                program, field = row["program"].strip(), row["target_id"].strip()
                exposure = row["exposure_id"].strip()
                band, quality = row["band"].strip(), row["quality"].strip()
                if "project" in row and row["project"] != profile["project"]:
                    raise ValueError(f"record belongs to project {row['project']}")
                stamp = datetime.fromisoformat(row["observed_at"].strip().replace("Z", "+00:00"))
                if stamp.utcoffset() is None:
                    raise ValueError("observed_at needs a UTC offset")
                stamp = stamp.astimezone(timezone.utc)
                night = observing_night(stamp, zone, boundary)
                if night > as_of:
                    continue
                if (program, field) not in lookup:
                    raise ValueError(f"unknown target {program}/{field}")
                target = lookup[program, field]
                for key in ("grid", "grid_version"):
                    recorded = (row.get(key) or "").strip()
                    if recorded and recorded != str(target.get(key) or ""):
                        raise ValueError(f"{key} mismatch for {program}/{field}: record uses {recorded}")
                policy = profile["programs"][program]
                bands = (target.get("recipe") or {}).get("bands", policy["bands"])
                if not band or (band not in bands and str(policy.get("kind", "")).lower() != "temp"):
                    raise ValueError(f"unknown band {band} for {program}")
                if not exposure or quality not in {"accepted", "rejected", "pending"}:
                    raise ValueError("exposure_id is required and quality must be accepted/rejected/pending")
                seconds = float(row["seconds"])
                if not math.isfinite(seconds) or seconds <= 0:
                    raise ValueError("seconds must be finite and positive")
                identity = program, field, band, stamp, seconds, quality
                if exposure in exposures:
                    if exposures[exposure] != identity:
                        raise ValueError(f"conflicting rows for exposure_id {exposure}")
                    duplicates += 1
                    continue
                exposures[exposure] = identity
                by_target[program, field].append((night, band, seconds, quality, stamp))
            except (ValueError, AttributeError, TypeError) as exc:
                raise ValueError(f"{path}, line {reader.line_num}: {exc}") from exc
    return by_target, duplicates


def _iso(day):
    return day.isoformat() if day is not None else None


def validate_exposures(profile, targets, path):
    """Check every record, including associations, duplicate IDs and pinned grids."""
    _load(profile, targets, path, date.max)


def _nights(start, end):
    return {start + timedelta(days=n) for n in range((end - start).days + 1)}


def _summarize(target, policy, exposures, start, end, complete, missing):
    counts = Counter()
    integration = Counter()
    band_days = defaultdict(set)
    credited_days = defaultdict(set)
    pending = defaultdict(set)
    recipe = defaultdict(Counter)
    is_temp = policy.get("kind", "").lower() == "temp"
    lower = instant(target["window_start"]) if is_temp and target.get("window_start") else None
    upper = instant(target["window_end"]) if is_temp and target.get("window_end") else None
    outside = 0
    for night, band, seconds, quality, stamp in exposures:
        if night >= start:
            counts[quality, band] += 1
        if quality == "pending":
            pending[band].add(night)
        elif quality == "accepted":
            band_days[band].add(night)
            if night >= start:
                integration[band] += seconds
            if (lower and stamp < lower) or (upper and seconds > (upper - stamp).total_seconds()):
                outside += int(night >= start)
                continue
            credited_days[band].add(night)
            if seconds >= policy["exposure_seconds"]:
                recipe[night][band] += 1

    active_bands = policy["bands"]
    reported_bands = list(dict.fromkeys([*active_bands, *(row[1] for row in exposures)]))
    observed = set().union(*band_days.values())
    visits = set().union(*(credited_days[b] for b in active_bands))
    if policy["visit_rule"] == "sequence":
        visits = {night for night, tally in recipe.items()
                  if all(tally[b] >= policy["exposures_per_band"] for b in policy["bands"])}
    pending_nights = set().union(*pending.values())
    observed_in_window = sorted(n for n in observed if n >= start)
    visits_in_window = sorted(n for n in visits if n >= start)
    last = max(visits, default=None)
    cadence = policy.get("cadence_nights")
    freshness = policy.get("freshness_nights")
    recent = _nights(end - timedelta(days=freshness - 1), end) if freshness else set()
    bands = {}
    for band in reported_bands:
        fresh = None
        if recent & credited_days[band]:
            fresh = True
        elif recent and recent <= complete and not (recent & pending[band]):
            fresh = False
        bands[band] = {
            "accepted_exposures": counts["accepted", band],
            "accepted_seconds": integration[band],
            "counts_complete": not missing and not any(n >= start for n in pending[band]),
            "observed_nights": sum(n >= start for n in band_days[band]),
            "last_good": _iso(max(credited_days[band], default=None)),
            "fresh": fresh, "in_current_recipe": band in active_bands,
        }
    uncertain = bool(missing or any(n >= start for n in pending_nights))
    rejected = sum(counts["rejected", b] for b in reported_bands)
    accepted = sum(counts["accepted", b] for b in reported_bands)
    pending_count = sum(counts["pending", b] for b in reported_bands)
    window_size = (end - start).days + 1
    latest_is_confirmed = None
    if last:
        after_visit = _nights(last + timedelta(days=1), end)
        latest_is_confirmed = after_visit <= complete and not bool(after_visit & pending_nights)
    gaps = []
    ordered_visits = sorted(visits)
    for prev, cur in zip(ordered_visits, ordered_visits[1:]):
        if cur < start:
            continue
        between = _nights(prev + timedelta(days=1), cur - timedelta(days=1))
        certain = between <= complete and not (between & pending_nights)
        gaps.append({"end": _iso(cur), "nights": (cur - prev).days, "certain": certain})
    return {
        "program": target["program"], "target_id": str(target["target_id"]),
        "ra_deg": target["ra_deg"], "dec_deg": target["dec_deg"],
        "group": target.get("group"), "grid": target.get("grid"),
        "accepted_exposures": accepted, "rejected_exposures": rejected,
        "outside_request_window_accepted": outside,
        "pending_exposures": pending_count, "counts_complete": not uncertain,
        "observed_nights": len(observed_in_window), "visit_nights": len(visits_in_window),
        "observed_night_fraction": None if uncertain else len(observed_in_window) / window_size,
        "last_visit_confirmed_latest": latest_is_confirmed,
        "last_visit": _iso(last), "revisit_gaps": gaps, "bands": bands,
        "due_from": _iso(last + timedelta(days=cadence[0])) if last and cadence else None,
        "due_by": _iso(last + timedelta(days=cadence[1])) if last and cadence else None,
    }


def _freshness(rows, programs):
    """Summarize pointing counts; overlapping fields cannot establish sky area."""
    summary = {}
    for name, policy in programs.items():
        if not policy.get("freshness_nights"):
            continue
        bands = {b: {"fresh": 0, "stale": 0, "unknown": 0} for b in policy["bands"]}
        combined = {"fresh": 0, "stale": 0, "unknown": 0}
        for row in rows:
            if row["program"] != name:
                continue
            states = []
            for band, counts in row["bands"].items():
                if not counts["in_current_recipe"]:
                    continue
                state = counts["fresh"]
                states.append(state)
                totals = bands.setdefault(band, {"fresh": 0, "stale": 0, "unknown": 0})
                totals[{True: "fresh", False: "stale", None: "unknown"}[state]] += 1
            if False in states:
                combined["stale"] += 1
            elif None in states:
                combined["unknown"] += 1
            else:
                combined["fresh"] += 1
        summary[name] = {"window_nights": policy["freshness_nights"],
                         "bands": bands, "all_bands": combined}
    return summary


def report(profile, targets, exposures_path, as_of: date, since: date = None):
    """Counts are for the inclusive window. Clocks use all records through as_of.

    Without a start, begin at the first exposure or declared complete night through
    the cutoff. Incomplete counts are lower bounds, including a lower bound of zero.
    """
    if since is not None and since > as_of:
        raise ValueError("since must be on or before as_of")
    data, duplicates = _load(profile, targets, exposures_path, as_of)
    complete = {date.fromisoformat(n) for n in profile.get("complete_nights", [])}
    complete = {night for night in complete if night <= as_of}
    if since is None:
        known = complete.union(row[0] for records in data.values() for row in records)
        since = min(known, default=as_of)
    missing = _nights(since, as_of) - complete
    rows = []
    for target in targets:
        key = target["program"], str(target["target_id"])
        policy = dict(profile["programs"][key[0]])
        overrides = target.get("recipe") or {}
        for name in ("bands", "exposure_seconds", "exposures_per_band"):
            if name in overrides:
                policy[name] = overrides[name]
        rows.append(_summarize(target, policy, data[key],
                               since, as_of, complete, missing))
    return {
        "project": profile["project"], "revision": profile["revision"],
        "since": _iso(since), "as_of": _iso(as_of), "duplicate_rows": duplicates,
        "window_nights": (as_of - since).days + 1,
        "incomplete_nights": sorted(n.isoformat() for n in missing),
        "fresh_pointing_counts": _freshness(rows, profile["programs"]), "rows": rows,
    }
