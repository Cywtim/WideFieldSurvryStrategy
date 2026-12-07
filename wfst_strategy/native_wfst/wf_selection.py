"""Observable WF revisit demand and explicit monthly/recent filter tradeoffs."""

from collections import defaultdict
from datetime import timedelta
from math import fsum


def recent_demand(visits, fields, bands, night, limits, monthly, weight=0.75):
    """Score known pointing/filter ages; unknown history is not a measured overdue visit.

    Both components lie in [0, 1]. Deadline/recent-overdue filters form the first
    tier; the weighted score orders filters within a tier. This is a priority,
    not a promise that the nightly capacity can service every due pointing.
    """
    minimum, maximum = limits
    fields = set(map(str, fields))
    latest = {}
    dates = defaultdict(set)
    for field, band, day in visits:
        field = str(field)
        if field not in fields or band not in bands or day >= night:
            continue
        key = (field, band)
        latest[key] = max(day, latest.get(key, day))
        if day >= night - timedelta(days=30):
            dates[key].add(day)
    peak = max(monthly.values(), default=0)
    stats = {}
    for band in bands:
        ages = [(night - latest[f, band]).days for f in fields if (f, band) in latest]
        gaps = [(right - left).days for (field, b), days in dates.items() if b == band
                for left, right in zip(sorted(days), sorted(days)[1:])]
        pressure = fsum(min(1, max(0, (age - minimum + 1) / (maximum - minimum + 1)))
                        for age in ages if age <= 2 * maximum) / len(fields) if fields else 0
        deficit = (peak - monthly[band]) / peak if peak else 0
        deadline = sum(age == maximum for age in ages)
        recent_overdue = sum(maximum < age <= 2 * maximum for age in ages)
        stats[band] = dict(known_fields=len(ages), unknown_fields=len(fields) - len(ages),
                           cooldown=sum(age < minimum for age in ages),
                           due=sum(minimum <= age <= maximum for age in ages),
                           deadline=deadline, overdue=sum(age > maximum for age in ages),
                           recent_overdue=recent_overdue,
                           older_overdue=sum(age > 2 * maximum for age in ages),
                           mean_age_nights=fsum(ages)/len(ages) if ages else None,
                           mean_observed_gap_nights=fsum(gaps)/len(gaps) if gaps else None,
                           observed_gap_count=len(gaps), recent_pressure=pressure,
                           monthly_deficit=deficit, critical=bool(deadline + recent_overdue),
                           score=weight * pressure + (1-weight) * deficit)
    ranking = sorted(bands, key=lambda b: (stats[b]["critical"], stats[b]["score"],
                                           stats[b]["deadline"]), reverse=True)
    return dict(cadence_nights=list(limits), eligible_field_ids=sorted(fields), field_count=len(fields),
                recent_weight=weight, monthly_weight=1-weight, by_band=stats, ranked_bands=ranking,
                priority_order=["deadline_or_recent_overdue", "weighted_recent_and_monthly_score", "deadline_count", "policy_order"],
                recent_overdue_max_age_nights=2*maximum,
                observed_gap_window_nights=30,
                note="Observed gaps require two accepted nights; unknown history is reported separately. "
                     "Visibility is a center-based opportunity screen, not a capacity or final shutter guarantee.")


def observable_fields(profile, targets, start, end, constraints=None):
    """Sample WF centers every minute, including altitude, Sun and Moon limits."""
    import numpy as np
    import astropy.units as u
    from astropy.coordinates import AltAz, SkyCoord, get_sun
    from astropy.time import Time
    from astropy.utils import iers
    from ..config import telescope_site
    from ..location import earth_location
    from ..moon import horizontal_moon
    from .night_config import altitude_limits

    constraints = constraints or {}
    defaults = profile.get("period_planning", {})
    inst = {**profile["instrument"], **defaults.get("instrument", {}), **constraints.get("instrument", {})}
    limits = {**defaults.get("period_limits", {}).get("WF", {}),
              **constraints.get("period_limits", {}).get("WF", {})}
    low, high = altitude_limits(profile, "WF", constraints)
    grid = profile["programs"]["WF"]["grid"]
    fields = {str(t["field_id"]): t for t in targets if t["program"] == "WF"
              and t.get("grid") == grid and t.get("active", True)}
    if not fields:
        return set()
    length = (end-start).total_seconds()
    offset = np.linspace(0, length, int(np.ceil(length/60))+1)
    times = Time(start) + offset*u.s
    place = earth_location(telescope_site(profile))
    with iers.conf.set_temp("auto_download", False), iers.conf.set_temp("auto_max_age", None):
        frame = AltAz(obstime=times, location=place, pressure=0*u.hPa)
        dark = get_sun(times).transform_to(frame).alt.deg <= limits.get("max_sun_altitude_deg", inst["max_sun_altitude_deg"])
        moon = horizontal_moon(times, frame)
        result = set()
        items = list(fields.items())
        for offset_index in range(0, len(items), 64):
            batch = items[offset_index:offset_index+64]
            coordinates = SkyCoord([t["ra_deg"] for _,t in batch], [t["dec_deg"] for _,t in batch], unit=u.deg)
            pos = coordinates[:, None].transform_to(frame)
            valid = dark & (pos.alt.deg >= low) & (pos.alt.deg <= high)
            valid &= pos.separation(moon).deg >= limits.get("min_moon_separation_deg", inst["min_moon_separation_deg"])
            for (field, target), mask in zip(batch, valid):
                edges = np.diff(np.r_[False, mask, False].astype(int))
                durations = offset[np.flatnonzero(edges == -1)-1] - offset[np.flatnonzero(edges == 1)]
                if np.any(durations >= profile["programs"]["WF"]["exposure_seconds"]):
                    result.add(field)
    return result


def project_revisit(visits, fields, bands, night, limits, planned):
    """Compare start-of-night history with a conditional all-accepted schedule."""
    fields = set(map(str, fields))
    latest = {}
    for field, band, day in visits:
        field = str(field)
        if field in fields and band in bands and day < night:
            latest[field, band] = max(day, latest.get((field, band), day))
    report = {}
    minimum, maximum = limits
    for band in bands:
        ages = {f: (night-latest[f,band]).days for f in fields if (f,band) in latest}
        observed = fields.intersection(map(str, planned.get(band, ())))
        before = {f for f,a in ages.items() if a > maximum}
        due = {f for f,a in ages.items() if minimum <= a <= maximum}
        deadline = {f for f,a in ages.items() if a == maximum}
        recent_overdue = {f for f,a in ages.items() if maximum < a <= 2*maximum}
        remaining = before-observed
        next_overdue = (before | deadline)-observed
        report[band] = dict(field_count=len(fields), known_fields=len(ages),
                            unknown_fields=len(fields)-len(ages), planned_fields=len(observed),
                            due_before=len(due), due_served=len(due & observed),
                            overdue_before=len(before), overdue_served=len(before & observed),
                            recent_overdue_before=len(recent_overdue),
                            recent_overdue_remaining=len(recent_overdue-observed),
                            older_overdue_remaining=len(remaining-recent_overdue),
                            overdue_remaining=len(remaining), overdue_remaining_field_ids=sorted(remaining),
                            deadline_unserved=len(deadline-observed),
                            next_night_overdue=len(next_overdue),
                            next_night_overdue_field_ids=sorted(next_overdue),
                            planned_in_cooldown=sum(ages.get(f, maximum) < minimum for f in observed))
    return report
