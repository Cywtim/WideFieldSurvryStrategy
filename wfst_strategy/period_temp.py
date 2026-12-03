"""Place temporary exposures at the boundaries of a timed survey scaffold."""

from collections import Counter
from datetime import datetime, timedelta, timezone
from functools import lru_cache
from itertools import islice, permutations
import math

import astropy.units as u
from astropy.coordinates import AltAz, SkyCoord, get_sun
from astropy.time import Time
from astropy.utils import iers
import numpy as np

from .config import coords, instant, numeric, telescope_site
from .location import earth_location
from .moon import horizontal_moon


MAX_REVIEW_ROUTES = 3
REVIEW_PROBE_LIMIT = 16


def _stamp(value):
    stamp = value if isinstance(value, datetime) else instant(value)
    if stamp.utcoffset() is None:
        raise ValueError("Boundary scheduling needs UTC offsets for all times")
    return stamp.astimezone(timezone.utc)


def _seconds(value):
    return timedelta(seconds=float(value))


def _close(row):
    return row["start"] + _seconds(row["seconds"])


@lru_cache(maxsize=8192)
def _arc(ra1, dec1, ra2, dec2):
    # Stable for coincident positions and across the 0/360-degree seam.
    a = math.sin(math.radians(dec2 - dec1) / 2) ** 2
    a += (math.cos(math.radians(dec1)) * math.cos(math.radians(dec2))
          * math.sin(math.radians(ra2 - ra1) / 2) ** 2)
    return math.degrees(2 * math.asin(math.sqrt(min(max(a, 0), 1))))


def _transition(left, right, inst):
    if left is None or right is None:
        return 0.0, 0.0, 0
    angle = _arc(left["ra_deg"], left["dec_deg"], right["ra_deg"], right["dec_deg"])
    slew = inst["slew_seconds"] if angle > 1e-8 else 0.0
    if inst.get("slew_rate_deg_per_second"):
        slew += angle / inst["slew_rate_deg_per_second"]
    change = int(left["band"] != right["band"])
    handoff = inst["readout_seconds"] + slew
    if left.get("boundary_temp"):
        # WFST's native extra_over_time already covers readout and the move.
        handoff = max(handoff, inst["temp_overhead_seconds"])
    return handoff + change * inst["filter_change_seconds"], angle, change


class _RequestSky:
    """Find observable subintervals, sampled at most once per minute."""
    def __init__(self, location, req, inst):
        self.origin = req["window_start"]
        length = (req["window_end"] - self.origin).total_seconds()
        self.offset = np.linspace(0, length, int(math.ceil(length / 60)) + 1)
        times = Time(self.origin) + self.offset * u.s
        frame = AltAz(obstime=times, location=location, pressure=0 * u.hPa)
        pos = SkyCoord(req["ra_deg"], req["dec_deg"], unit=u.deg).transform_to(frame)
        self.alt = pos.alt.deg
        valid = (self.alt >= req["min_altitude_deg"]) & (self.alt <= req["max_altitude_deg"])
        valid &= get_sun(times).transform_to(frame).alt.deg <= inst["max_sun_altitude_deg"]
        if inst["min_moon_separation_deg"]:
            valid &= pos.separation(horizontal_moon(times, frame)).deg >= inst["min_moon_separation_deg"]
        edges = np.diff(np.r_[False, valid, False].astype(int))
        self.windows = [(self.origin + _seconds(self.offset[i]), self.origin + _seconds(self.offset[j]))
                        for i, j in zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1) - 1)
                        if j > i]

    def next_start(self, earliest, duration):
        for opening, closing in self.windows:
            start = max(earliest, opening)
            if start + _seconds(duration) <= closing:
                return start
        return None

    def altitude(self, stamp):
        return float(np.interp((stamp - self.origin).total_seconds(), self.offset, self.alt))


def _visible_science(changed, location, inst, issues=None):
    """Check actual shifted pointings at both shutters and at most 60 s apart."""
    if not changed:
        return True
    ras, decs, stamps, low, high, moon_limits = [], [], [], [], [], []
    owners = []
    for index, (period, row) in enumerate(changed):
        limits = row.get("shutter_limits", period)
        offsets = np.linspace(0.0, row["seconds"], math.ceil(row["seconds"] / 60.0) + 1)
        for offset in offsets:
            owners.append(index)
            stamps.append(row["start"] + _seconds(offset))
            ras.append(row["ra_deg"])
            decs.append(row["dec_deg"])
            low.append(limits.get("min_altitude_deg", inst["min_altitude_deg"]))
            high.append(limits.get("max_altitude_deg", inst["max_altitude_deg"]))
            moon_limits.append(limits.get("min_moon_separation_deg", inst["min_moon_separation_deg"]))
    times = Time(stamps)
    frame = AltAz(obstime=times, location=location, pressure=0 * u.hPa)
    pos = SkyCoord(ras, decs, unit=u.deg).transform_to(frame)
    bad_alt = (pos.alt.deg < low) | (pos.alt.deg > high)
    if issues is None and np.any(bad_alt):
        return False
    bad_sun = get_sun(times).transform_to(frame).alt.deg > inst["max_sun_altitude_deg"]
    if issues is None and np.any(bad_sun):
        return False
    bad_moon = (pos.separation(horizontal_moon(times, frame)).deg < moon_limits
                if any(moon_limits) else np.zeros(len(stamps), dtype=bool))
    valid = not np.any(bad_alt | bad_sun | bad_moon)
    if issues is not None and not valid:
        failures = {}
        for label, mask in (("altitude", bad_alt), ("sun_altitude", bad_sun), ("moon_separation", bad_moon)):
            for owner in set(owners[i] for i in np.flatnonzero(mask)):
                failures.setdefault(owner, []).append(label)
        for index, reasons in sorted(failures.items()):
            period, row = changed[index]
            issues.append(dict(period=period["id"], target=row["target_id"], band=row["band"],
                               start_utc=row["start"].isoformat(), failed=reasons))
    return valid


def _request(raw, inst, start, end, last_boundary):
    request = dict(raw)
    request["ra_deg"], request["dec_deg"] = coords(raw["ra_deg"], raw["dec_deg"])
    if not isinstance(raw["target_id"], str) or not raw["target_id"].strip():
        raise ValueError("A temp request needs a target_id")
    bands = raw["bands"]
    if not isinstance(bands, (list, tuple)) or not bands or any(not isinstance(b, str) or not b.strip() for b in bands) or len(set(bands)) != len(bands):
        raise ValueError("Each temp recipe needs distinct nonempty band names")
    if raw.get("placement", "auto") != "auto":
        raise ValueError("Independent temporary requests use placement 'auto'")
    pins = raw.get("boundary_by_band", {})
    if not isinstance(pins, dict) or any(band not in bands for band in pins):
        raise ValueError("boundary_by_band must map requested bands to boundary numbers")
    if any(type(i) is not int or not 0 <= i <= last_boundary for i in pins.values()):
        raise ValueError(f"boundary_by_band must use integer boundaries from 0 to {last_boundary}")
    request["placement"] = "auto"
    request["boundary_by_band"] = pins
    request["window_start"] = max(start, _stamp(raw.get("window_start") or start))
    request["window_end"] = min(end, _stamp(raw.get("window_end") or end))
    request["exposure_seconds"] = numeric(raw["exposure_seconds"], "exposure_seconds", 0.001, 86400)
    request["exposures_per_band"] = numeric(raw.get("exposures_per_band", 1), "exposures_per_band", 1, 10000, integer=True)
    for key in ("min_altitude_deg", "max_altitude_deg"):
        request[key] = numeric(raw.get(key, inst[key]), key, -90, 90)
    request["min_altitude_deg"] = max(request["min_altitude_deg"], inst["min_altitude_deg"])
    request["max_altitude_deg"] = min(request["max_altitude_deg"], inst["max_altitude_deg"])
    if request["min_altitude_deg"] > request["max_altitude_deg"]:
        raise ValueError("Invalid temp altitude range")
    if raw.get("max_gap_seconds") is not None:
        request["max_gap_seconds"] = numeric(raw["max_gap_seconds"], "max_gap_seconds", 0, 86400 * 365)
    request["priority"] = numeric(raw.get("priority", 0), "priority", -1e6, 1e6)
    for key in ("ordered", "allow_split"):
        if key in raw and not isinstance(raw[key], bool):
            raise ValueError(f"{key} must be true or false")
    return request


def _leg(left, right):
    if left is not None and right is not None:
        return _arc(left["ra_deg"], left["dec_deg"], right["ra_deg"], right["dec_deg"])
    return None


def _period_label(period):
    return {"id": period["id"], "kind": period["kind"]} if period else None


def _pointing(row):
    if row is None:
        return None
    return dict(target_id=row.get("target_id", row.get("object_name")), band=row["band"],
                ra_deg=row["ra_deg"], dec_deg=row["dec_deg"])


def _neighbors(periods, boundary):
    left = periods[boundary - 1] if boundary else None
    right = periods[boundary] if boundary < len(periods) else None
    return left, right


def _boundary_cost(periods, boundary, blocks, inst):
    left, right = _neighbors(periods, boundary)
    a, b = left["rows"][-1] if left else None, right["rows"][0] if right else None
    direct = _transition(a, b, inst)
    stops = [a]
    for row in blocks:
        stops.extend([row] * row["count"])
    stops.append(b)
    legs = [_transition(p, q, inst) for p, q in zip(stops, stops[1:])]
    return tuple(sum(values) - base for values, base in zip(zip(*legs), direct))


def _science_scaffold(periods, start, end, inst):
    ready = []
    previous = None
    for period in periods:
        if not period["rows"]:
            raise ValueError(f"Empty science period: {period['id']}")
        rows = []
        low = numeric(period.get("min_altitude_deg", inst["min_altitude_deg"]), "period min_altitude_deg", -90, 90)
        high = numeric(period.get("max_altitude_deg", inst["max_altitude_deg"]), "period max_altitude_deg", -90, 90)
        if low > high:
            raise ValueError(f"Invalid altitude range for period {period['id']}")
        numeric(period.get("min_moon_separation_deg", inst["min_moon_separation_deg"]), "period moon separation", 0, 180)
        for i, source in enumerate(period["rows"]):
            row = dict(source)
            if period["kind"] == "temp":
                row["boundary_temp"] = True
            row["start"] = _stamp(row["start"])
            row["seconds"] = numeric(row["seconds"], "science exposure seconds", 0.001, 86400)
            row["ra_deg"], row["dec_deg"] = coords(row["ra_deg"], row["dec_deg"])
            if not isinstance(row["band"], str) or not row["band"].strip() or row["start"] < start or _close(row) > end:
                raise ValueError(f"Science exposure outside allocation or without a filter: {period['id']}")
            gap = (row["start"] - _close(previous)).total_seconds() if previous else 0
            if gap < -0.001:
                raise ValueError(f"Overlapping science scaffold in {period['id']}")
            # Retain the native timing inside a science run. At an edited gap or
            # a period handoff, delay can be absorbed up to the required setup.
            handoff = min(max(0, gap), _transition(previous, row, inst)[0]) if i == 0 or row.get("released_before") else max(0, gap)
            rows.append((row, _seconds(handoff)))
            previous = row
        ready.append(rows)
    return ready


def _simulate(periods, scaffold, slots, requests, skies, inst, start, end, reclaim=False):
    output, placements, changed = [], [], []
    previous = None
    last_visit = {}
    worst_altitude = 90.0
    max_delay = 0.0
    waiting_seconds = 0.0
    for boundary, blocks in enumerate(slots):
        left, right = _neighbors(periods, boundary)
        placed_here = []
        for block in blocks:
            key = block["target_id"]
            req, sky = requests[key], skies[key]
            rows = []
            for _ in range(block["count"]):
                cursor = _close(previous) + _seconds(_transition(previous, block, inst)[0]) if previous else start
                opened = sky.next_start(cursor, block["seconds"])
                if opened is None:
                    return None, f"{key}: visibility or request window"
                waiting_seconds += (opened - cursor).total_seconds()
                closed = opened + _seconds(block["seconds"])
                limit = req.get("max_gap_seconds")
                if key in last_visit and limit is not None and (opened - last_visit[key]).total_seconds() > limit:
                    return None, f"{key}: maximum inter-exposure gap"
                alt = sky.altitude(opened)
                close_alt = sky.altitude(closed)
                lowest = min(alt, close_alt)
                worst_altitude = min(worst_altitude, lowest)
                row = dict(block, start=opened, end=closed, altitude_deg=alt, close_altitude_deg=close_alt, min_altitude_deg=lowest)
                rows.append(row)
                previous = row
                last_visit[key] = closed
            # Adjacent bands for a single request at the same boundary form one period.
            if placed_here and placed_here[-1]["target_id"] == key:
                placed_here[-1]["rows"].extend(rows)
            else:
                suffix = sum(p["target_id"] == key for p in placed_here)
                label = f"temp/{key}/{boundary}" + (f"/{suffix+1}" if suffix else "")
                placed_here.append({"id": label, "kind": "temp", "target_id": key,
                                    "boundary": boundary, "rows": rows})
        prior = left["rows"][-1] if left else None
        next_science = right["rows"][0] if right else None
        for index, period in enumerate(placed_here):
            rows = period["rows"]
            following = placed_here[index + 1]["rows"][0] if index + 1 < len(placed_here) else next_science
            # Marginal cost of appending each reservation at this boundary.
            # These differences telescope to the actual total even for multiple targets.
            route = [prior, *rows, next_science]
            direct = _transition(prior, next_science, inst)
            steps = [_transition(a, b, inst) for a, b in zip(route, route[1:])]
            cost = tuple(sum(column) - base for column, base in zip(zip(*steps), direct))
            # Geometry uses the actual adjacent commands, including other temp targets.
            incoming = _leg(prior, rows[0])
            outgoing = _leg(rows[-1], following)
            direct_arc = _leg(prior, following)
            opening_alt = rows[0]["altitude_deg"]
            closing_alt = rows[-1]["close_altitude_deg"]
            trend = "rising" if closing_alt > opening_alt else "setting" if closing_alt < opening_alt else "level"
            placements.append(dict(target_id=period["target_id"], boundary=boundary,
                                   before_period=left["id"] if left else None,
                                   after_period=right["id"] if right else None,
                                   bands=list(dict.fromkeys(row["band"] for row in rows)),
                                   start=rows[0]["start"], end=_close(rows[-1]),
                                   min_altitude_deg=min(row["min_altitude_deg"] for row in rows),
                                   added_setup_seconds=cost[0], extra_slew_deg=cost[1],
                                   extra_filter_changes=cost[2], placement="auto",
                                   after_science_period=_period_label(left), before_science_period=_period_label(right),
                                   previous_pointing=_pointing(prior), next_pointing=_pointing(following),
                                   incoming_deg=incoming, outgoing_deg=outgoing, direct_deg=direct_arc,
                                   detour_deg=(incoming or 0.) + (outgoing or 0.) - (direct_arc or 0.),
                                   open_altitude_deg=opening_alt, close_altitude_deg=closing_alt, altitude_trend=trend))
            prior = rows[-1]
        output.extend(placed_here)
        if not right:
            break
        rows = []
        credit = timedelta(0)
        for i, (source, gap) in enumerate(scaffold[boundary]):
            if reclaim and source.get("released_start") is not None and right["kind"] != "temp":
                release = _stamp(source["released_start"])
                if not source.get("released_before") or not start <= release <= source["start"]:
                    raise ValueError("released_start must identify a removed in-period reservation")
                credit += source["start"] - release
            candidates = [source["start"] - credit]
            if previous is not None:
                if blocks and i == 0:
                    gap = _seconds(_transition(previous, source, inst)[0])
                candidates.append(_close(previous) + gap)
            opened = max(candidates)
            row = dict(source, start=opened, end=opened + _seconds(source["seconds"]))
            if opened != source["start"] and right["kind"] == "temp":
                return None, "locked existing temporary period"
            if _close(row) > end:
                return None, "allocation end"
            if opened != source["start"]:
                changed.append((right, row))
                max_delay = max(max_delay, (opened - source["start"]).total_seconds())
            rows.append(row)
            previous = row
        output.append(dict(right, rows=rows))
    if previous is not None and _close(previous) > end:
        return None, "allocation end"
    return (output, placements, changed, worst_altitude, max_delay, waiting_seconds), None


def _trials(slots, request, blocks, periods, scaffold, sky, end, inst, bound, *, geometry_first=False):
    """Depth-first exact search over chronological gaps and remaining band subsets.

    A cached lower bound includes the best remaining setup and angular cost,
    but no visibility waits. Partial routes worse than a feasible result can
    be pruned without retaining factorially many complete timetables.
    """
    bands = tuple(request["bands"])
    full = (1 << len(bands)) - 1
    # Existing reservations are ordered; a new request can be placed anywhere
    # between them, including in front of a later high-priority reservation.
    # Leave time for all remaining science integrations and unreleased native
    # intra-period gaps. This conservative bound discards impossible windows
    # without assuming science timestamps can move forward.
    latest_close = [end] * len(slots)
    for i in reversed(range(len(scaffold))):
        occupied = sum(row["seconds"] + (gap.total_seconds() if j else 0)
                       for j, (row, gap) in enumerate(scaffold[i]))
        latest_close[i] = latest_close[i + 1] - _seconds(occupied)
    gaps = []
    for boundary, slot in enumerate(slots):
        left, right = _neighbors(periods, boundary)
        nodes = [left["rows"][-1] if left else None, *slot, right["rows"][0] if right else None]
        earliest = request["window_start"]
        if left:
            credit = sum((r["start"] - _stamp(r["released_start"]) for r in left["rows"]
                          if r.get("released_start") is not None and left["kind"] != "temp"), timedelta(0))
            earliest = max(earliest, _close(left["rows"][-1]) - credit)
        opened = sky.next_start(earliest, request["exposure_seconds"])
        if opened is None or opened + _seconds(request["exposure_seconds"]) > latest_close[boundary]:
            continue
        gaps.extend((boundary, i, a, b) for i, (a, b) in enumerate(zip(nodes, nodes[1:])))

    @lru_cache(None)
    def options(index, remaining):
        boundary, _, a, b = gaps[index]
        base = _transition(a, b, inst)
        opts = [(0, (), 0.0, 0.0)]
        available = [i for i in range(len(bands)) if remaining & (1 << i)]
        allowed = [i for i in available if request["boundary_by_band"].get(bands[i], boundary) == boundary]
        sizes = range(1, len(allowed) + 1) if request.get("allow_split", True) else (len(available),)
        for size in sizes:
            if not size:
                continue
            # In ordered mode, the next occupied gap receives a prefix of the remaining recipe.
            choices = (available[:size],) if request.get("ordered") else permutations(allowed, size)
            for choice in choices:
                if not choice or any(i not in allowed for i in choice):
                    continue
                seq = tuple(blocks[bands[i]] for i in choice)
                path = (a, *seq, b)
                steps = [_transition(x, y, inst) for x, y in zip(path, path[1:])]
                cost = sum(x[0] for x in steps) - base[0]
                for block in seq:
                    cost += (block["count"] - 1) * _transition(block, block, inst)[0]
                arc = sum(x[1] for x in steps) - base[1]
                mask = sum(1 << i for i in choice)
                opts.append((mask, seq, cost, arc))
        return opts

    def order(cost, arc):
        return (arc, cost) if geometry_first else (cost, arc)

    @lru_cache(None)
    def lower(index, remaining):
        if not remaining:
            return 0., 0.
        if index == len(gaps):
            return math.inf, math.inf
        value = (math.inf, math.inf)
        for mask, _, cost, arc in options(index, remaining):
            tail = lower(index + 1, remaining ^ mask)
            first, second = order(cost, arc)
            value = min(value, (first + tail[0], second + tail[1]))
        return value

    additions = {}
    baseline = [_boundary_cost(periods, i, s, inst) for i, s in enumerate(slots) if s]
    def walk(index, remaining, cost, arc):
        if not remaining:
            proposed = []
            for n, slot in enumerate(slots):
                cell = []
                for i in range(len(slot) + 1):
                    cell.extend(additions.get((n, i), ()))
                    if i < len(slot):
                        cell.append(slot[i])
                proposed.append(tuple(cell))
            yield (round(cost, 7), round(arc, 7)), proposed
            return
        if index == len(gaps):
            return
        viable = []
        for option in options(index, remaining):
            mask, _, seconds, angle = option
            tail = lower(index + 1, remaining ^ mask)
            first, second = order(cost + seconds, arc + angle)
            estimate = (round(first + tail[0], 7), round(second + tail[1], 7))
            if math.isfinite(estimate[0]) and estimate <= bound():
                viable.append((estimate, option))
        for estimate, (mask, seq, seconds, angle) in sorted(viable, key=lambda item: item[0]):
            if estimate > bound():
                break
            gap = gaps[index][:2]
            additions[gap] = seq
            yield from walk(index + 1, remaining ^ mask, cost + seconds, arc + angle)
            del additions[gap]
    yield from walk(0, full, sum(c[0] for c in baseline), sum(c[1] for c in baseline))


def schedule(periods, requests, profile, start, end, *, instrument=None):
    """Insert complete requests into a dated sequence, returning independent temp periods.

    Each period has id, kind and ordered rows with UTC start, seconds, band and
    ra_deg/dec_deg. A released_before row marks a removed reservation that may
    absorb delay. Site and instrument come from the profile; per-period altitude
    and Moon limits can describe a distinct native science program.
    """
    return _search(periods, requests, profile, start, end, instrument, measure_gaps=False)


def science_reservations(periods, requests, profile, start, end, instrument, *, diagnostics=None):
    """Estimate time to reserve at science boundaries before regenerating the native night.

    Temp visits obey their own visibility and deadline. Later science commands are
    placeholders for measuring lost time. Only the reservation durations leave this function.
    """
    estimate = _search(periods, requests, profile, start, end, instrument, measure_gaps=True)
    if diagnostics is not None:
        diagnostics.extend(estimate["diagnostics"])
    seconds = {}
    prior_delay = 0
    boundary = 0
    last_science_end = start
    for period in estimate["periods"]:
        rows = period["rows"]
        if period["kind"] == "temp":
            if boundary == len(periods):
                seconds[boundary] = math.ceil((_close(rows[-1]) - last_science_end).total_seconds())
            continue
        first_delay = (rows[0]["start"] - rows[0]["original_start"]).total_seconds()
        if first_delay > prior_delay + .001:
            seconds[boundary] = math.ceil(first_delay - prior_delay)
        prior_delay = (rows[-1]["start"] - rows[-1]["original_start"]).total_seconds()
        last_science_end = _close(rows[-1])
        boundary += 1
    return seconds


def _placement_totals(placements):
    return (sum(p["added_setup_seconds"] for p in placements), sum(p["extra_slew_deg"] for p in placements),
            sum(p["extra_filter_changes"] for p in placements))


def _candidate(visits, binding, result, prior_totals):
    setup, arc, filters = _placement_totals(result[1])
    return dict(boundary_by_band=binding, added_setup_seconds=setup - prior_totals[0],
                extra_slew_deg=arc - prior_totals[1], extra_filter_changes=filters - prior_totals[2],
                visibility_wait_seconds=result[5], min_altitude_deg=min(v["min_altitude_deg"] for v in visits),
                max_science_delay_seconds=result[4],
                visits=[dict(v, start=v["start"].isoformat(), end=v["end"].isoformat()) for v in visits])


def _search(periods, requests, profile, start, end, instrument, *, measure_gaps):
    start, end = _stamp(start), _stamp(end)
    if end <= start:
        raise ValueError("The allocation end must follow its start")
    inst = dict(profile["instrument"], **(instrument or {}))
    inst.setdefault("temp_overhead_seconds", 0)
    inst.setdefault("max_altitude_deg", 90)
    for key in ("readout_seconds", "filter_change_seconds", "slew_seconds", "temp_overhead_seconds"):
        inst[key] = numeric(inst[key], key, 0, 86400)
    if "slew_rate_deg_per_second" in inst:
        inst["slew_rate_deg_per_second"] = numeric(inst["slew_rate_deg_per_second"], "slew rate", 1e-8, 360)
    for key in ("min_altitude_deg", "max_altitude_deg", "max_sun_altitude_deg"):
        inst[key] = numeric(inst[key], key, -90, 90)
    inst["min_moon_separation_deg"] = numeric(inst["min_moon_separation_deg"], "min_moon_separation_deg", 0, 180)
    schedule_end = end + (end - start) if measure_gaps else end
    scaffold = _science_scaffold(periods, start, end, inst)
    periods = [dict(p, rows=[r for r, _ in rows]) for p, rows in zip(periods, scaffold)]
    if len(set(p["id"] for p in periods)) != len(periods):
        raise ValueError("Science period IDs must be unique")
    movable = any(row.get("released_start") is not None for p in periods for row in p["rows"])
    prepared = [_request(r, inst, start, end, len(periods)) for r in requests]
    prepared.sort(key=lambda r: (-r.get("priority", 0), r["window_end"], r["target_id"]))
    by_id = {r["target_id"]: r for r in prepared}
    if len(by_id) != len(prepared):
        raise ValueError("Duplicate temporary target_id")
    location = earth_location(telescope_site(profile))
    slots = [()] * (len(periods) + 1)
    selected, _ = _simulate(periods, scaffold, slots, by_id, {}, inst, start, end)
    skies, unplaced, diagnostics = {}, [], []
    with iers.conf.set_temp("auto_download", False), iers.conf.set_temp("auto_max_age", None):
        for request in prepared:
            key = request["target_id"]
            reasons = Counter()
            best = None
            tested = 0
            alternatives_tested = 0
            shortlist = {}
            least_detour = None
            winning_signature = None
            prior_totals = _placement_totals(selected[1])
            if request["window_end"] > request["window_start"]:
                skies[key] = _RequestSky(location, request, inst)
            if key in skies and skies[key].windows:
                blocks = {b: dict(target_id=key, object_name=key, ra_deg=request["ra_deg"], dec_deg=request["dec_deg"],
                                  band=b, seconds=request["exposure_seconds"], count=request["exposures_per_band"],
                                  boundary_temp=True) for b in request["bands"]}
                # The best solution retains the exact branch-and-bound search. Allow a
                # limited number of more expensive routes to find alternative boundaries.
                def bound():
                    if best is not None and (alternatives_tested >= REVIEW_PROBE_LIMIT or
                                             len(request["boundary_by_band"]) == len(request["bands"])):
                        return best[0][:2]
                    if len(shortlist) == MAX_REVIEW_ROUTES:
                        return max(entry[0][:2] for entry in shortlist.values())
                    return math.inf, math.inf
                def review_routes():
                    args = (slots, request, blocks, periods, scaffold, skies[key], schedule_end, inst)
                    yield from _trials(*args, bound)
                    if best is None or len(request["boundary_by_band"]) == len(request["bands"]):
                        return
                    # Compare a short-detour option even if its filter overhead excluded
                    # it from the time-first shortlist. Cap the extra visibility simulations.
                    def angle_bound():
                        return least_detour[0][:2]
                    yield from islice(_trials(*args, angle_bound, geometry_first=True), REVIEW_PROBE_LIMIT)

                for route, proposed in review_routes():
                    tested += 1
                    if best is not None and route > best[0][:2]:
                        alternatives_tested += 1
                    # Keep approved shutter times when possible. Also try repacking a
                    # science suffix into only the explicitly released reservations.
                    rejection = None
                    for reclaim in (False, True) if movable else (False,):
                        result, reason = _simulate(periods, scaffold, proposed, by_id, skies, inst,
                                                   start, schedule_end, reclaim=reclaim)
                        if reason:
                            rejection = reason
                            continue
                        if not measure_gaps and not _visible_science(result[2], location, inst):
                            rejection = "shifted science visibility"
                            continue
                        visits = [p for p in result[1] if p["target_id"] == key]
                        lowest = min(p["min_altitude_deg"] for p in visits)
                        score = (round(route[0] + result[5], 7), route[1], -lowest, result[4],
                                 len(result[2]))
                        binding = {band: visit["boundary"] for visit in visits for band in visit["bands"]}
                        signature = tuple(binding[band] for band in request["bands"])
                        if signature not in shortlist or score < shortlist[signature][0]:
                            if len(shortlist) == MAX_REVIEW_ROUTES and signature not in shortlist:
                                worst = max(shortlist, key=lambda sig: shortlist[sig][0])
                                if score < shortlist[worst][0]:
                                    del shortlist[worst]
                            if len(shortlist) < MAX_REVIEW_ROUTES or signature in shortlist:
                                shortlist[signature] = (score, _candidate(visits, binding, result, prior_totals))
                        angle_score = (score[1], score[0], *score[2:])
                        if least_detour is None or angle_score < least_detour[0]:
                            least_detour = (angle_score, score, signature, _candidate(visits, binding, result, prior_totals))
                        if best is None or score < best[0]:
                            best = score, proposed, result
                            winning_signature = signature
                        rejection = None
                        break
                    if rejection:
                        reasons[rejection] += 1
            else:
                reasons["no observable interval in request window"] += 1
            if best is None and not reasons:
                reasons["no boundary fits within the request and allocation windows"] += 1
            if least_detour:
                _, score, signature, candidate = least_detour
                if signature not in shortlist and len(shortlist) == MAX_REVIEW_ROUTES:
                    alternatives = (sig for sig in shortlist if sig != winning_signature)
                    del shortlist[max(alternatives, key=lambda sig: shortlist[sig][0])]
                shortlist.setdefault(signature, (score, candidate))
            candidates = []
            for signature in sorted(shortlist, key=lambda sig: (sig != winning_signature, shortlist[sig][0])):
                candidates.append(shortlist[signature][1])
            if candidates:
                nearest = min(candidates, key=lambda c: c["extra_slew_deg"])
                for candidate in candidates:
                    candidate["geometry_preferred"] = candidate is nearest
            diagnostics.append(dict(target_id=key, placement="auto", evaluated=tested,
                                    rejected=dict(reasons), candidates=candidates))
            if best is None:
                unplaced.append(dict(target_id=key, reason="; ".join(sorted(reasons))))
            else:
                _, slots, selected = best
    return dict(periods=selected[0], placements=selected[1], unplaced=unplaced, diagnostics=diagnostics,
                max_science_delay_seconds=selected[4], visibility_wait_seconds=selected[5])
