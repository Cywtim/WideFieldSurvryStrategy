"""Place temporary exposures at the boundaries of a timed survey scaffold."""

from collections import Counter
from datetime import datetime, timedelta, timezone
from functools import lru_cache
from itertools import permutations
import math

import astropy.units as u
from astropy.coordinates import AltAz, SkyCoord, get_sun
from astropy.time import Time
from astropy.utils import iers
import numpy as np

from .config import coords, instant, numeric, telescope_site
from .location import earth_location
from .moon import horizontal_moon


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
        offsets = np.linspace(0.0, row["seconds"], math.ceil(row["seconds"] / 60.0) + 1)
        for offset in offsets:
            owners.append(index)
            stamps.append(row["start"] + _seconds(offset))
            ras.append(row["ra_deg"])
            decs.append(row["dec_deg"])
            low.append(period.get("min_altitude_deg", inst["min_altitude_deg"]))
            high.append(period.get("max_altitude_deg", inst["max_altitude_deg"]))
            moon_limits.append(period.get("min_moon_separation_deg", inst["min_moon_separation_deg"]))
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


def _request(raw, inst, start, end):
    request = dict(raw)
    request["ra_deg"], request["dec_deg"] = coords(raw["ra_deg"], raw["dec_deg"])
    if not isinstance(raw["target_id"], str) or not raw["target_id"].strip():
        raise ValueError("A temp request needs a target_id")
    bands = raw["bands"]
    if not isinstance(bands, (list, tuple)) or not bands or any(not isinstance(b, str) or not b.strip() for b in bands) or len(set(bands)) != len(bands):
        raise ValueError("Each temp recipe needs distinct nonempty band names")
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
                lowest = min(alt, sky.altitude(closed))
                worst_altitude = min(worst_altitude, lowest)
                row = dict(block, start=opened, end=closed, altitude_deg=alt, min_altitude_deg=lowest)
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
        for period in placed_here:
            rows = period["rows"]
            # Marginal cost of appending each reservation at this boundary.
            # These differences telescope to the actual total even for multiple targets.
            route = [prior, *rows, next_science]
            direct = _transition(prior, next_science, inst)
            steps = [_transition(a, b, inst) for a, b in zip(route, route[1:])]
            cost = tuple(sum(column) - base for column, base in zip(zip(*steps), direct))
            prior = rows[-1]
            placements.append(dict(target_id=period["target_id"], boundary=boundary,
                                   before_period=left["id"] if left else None,
                                   after_period=right["id"] if right else None,
                                   bands=list(dict.fromkeys(row["band"] for row in rows)),
                                   start=rows[0]["start"], end=_close(rows[-1]),
                                   min_altitude_deg=min(row["min_altitude_deg"] for row in rows),
                                   added_setup_seconds=cost[0], extra_slew_deg=cost[1],
                                   extra_filter_changes=cost[2]))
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


def _trials(slots, request, blocks, periods, scaffold, sky, end, inst, bound):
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
        _, _, a, b = gaps[index]
        base = _transition(a, b, inst)
        opts = [(0, (), 0.0, 0.0)]
        available = [i for i in range(len(bands)) if remaining & (1 << i)]
        sizes = range(1, len(available) + 1) if request.get("allow_split", True) else (len(available),)
        for size in sizes:
            if not size:
                continue
            # In ordered mode, the next occupied gap receives a prefix of the remaining recipe.
            choices = (available[:size],) if request.get("ordered") else permutations(available, size)
            for choice in choices:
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

    @lru_cache(None)
    def lower(index, remaining):
        if not remaining:
            return 0., 0.
        if index == len(gaps):
            return math.inf, math.inf
        value = (math.inf, math.inf)
        for mask, _, cost, arc in options(index, remaining):
            tail = lower(index + 1, remaining ^ mask)
            value = min(value, (cost + tail[0], arc + tail[1]))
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
            estimate = (round(cost + seconds + tail[0], 7), round(arc + angle + tail[1], 7))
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


def science_reservations(periods, requests, profile, start, end, instrument):
    """Estimate time to reserve at science boundaries before regenerating the native night.

    Temp visits obey their own visibility and deadline. Later science commands are
    placeholders for measuring lost time. Only the reservation durations leave this function.
    """
    estimate = _search(periods, requests, profile, start, end, instrument, measure_gaps=True)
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
    prepared = [_request(r, inst, start, end) for r in requests]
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
            if request["window_end"] > request["window_start"]:
                skies[key] = _RequestSky(location, request, inst)
            if key in skies and skies[key].windows:
                blocks = {b: dict(target_id=key, object_name=key, ra_deg=request["ra_deg"], dec_deg=request["dec_deg"],
                                  band=b, seconds=request["exposure_seconds"], count=request["exposures_per_band"],
                                  boundary_temp=True) for b in request["bands"]}
                # Evaluate cheap travel costs first. Later candidates cannot win
                # once their setup/angle is strictly worse than a feasible plan.
                def bound():
                    return (math.inf, math.inf) if best is None else best[0][:2]
                trials = _trials(slots, request, blocks, periods, scaffold, skies[key], schedule_end, inst, bound)
                for route, proposed in trials:
                    tested += 1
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
                        lowest = min(p["min_altitude_deg"] for p in result[1] if p["target_id"] == key)
                        score = (round(route[0] + result[5], 7), route[1], -lowest, result[4],
                                 len(result[2]))
                        if best is None or score < best[0]:
                            best = score, proposed, result
                        rejection = None
                        break
                    if rejection:
                        reasons[rejection] += 1
            else:
                reasons["no observable interval in request window"] += 1
            if best is None and not reasons:
                reasons["no boundary fits within the request and allocation windows"] += 1
            diagnostics.append(dict(target_id=key, evaluated=tested, rejected=dict(reasons)))
            if best is None:
                unplaced.append(dict(target_id=key, reason="; ".join(sorted(reasons))))
            else:
                _, slots, selected = best
    return dict(periods=selected[0], placements=selected[1], unplaced=unplaced, diagnostics=diagnostics,
                max_science_delay_seconds=selected[4], visibility_wait_seconds=selected[5])
