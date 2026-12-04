"""Place missing project temp visits in real gaps around WF and DH periods."""

from collections import Counter
from datetime import timedelta
from itertools import groupby
import json
import math
import re

import numpy as np

from .. import config
from ..location import earth_location
from ..period_compare import compare
from ..period_temp import _RequestSky, _arc, _close, _leg, _pointing, _transition


def _command_name(target):
    name = target["target_id"]
    if target["field_id"] is not None and name == f"WF{target['field_id']}sci":
        return name + "-1"  # The WFST grid's nominal, undithered command.
    return name


def _block_key(visit):
    return visit.get("legacy_group", visit["target_id"]), visit["band"]


class ProjectBoundaries:
    def __init__(self, profile, start, end, instrument, limits):
        self.profile, self.start, self.end = profile, start, end
        self.inst = {**instrument, **limits.get("temp", {})}
        self.location = earth_location(config.telescope_site(profile))
        self.native_grid = None
        self.sky = {}
        self.catalog = {}
        recipe = json.loads((profile["_root"] / profile["native"]["recipe"]).read_text())
        if recipe.get("optional_temp_catalog"):
            self.catalog = {r["source_name"]: r for r in config.table(profile["_root"] / recipe["optional_temp_catalog"],
                                                                      ("source_name", "ra_deg", "dec_deg"))}

    def _source(self, target):
        name, field = target["target_id"], target["field_id"]
        if field is None:
            source = self.catalog[name]
            ra, dec = config.coords(source["ra_deg"], source["dec_deg"])
        else:
            # Use the same native nominal command as SequenceWriter.adding_extra_pointing_target,
            # including catalog fields that are outside the current WF footprint.
            if self.native_grid is None:
                self.native_grid = np.load(self.profile["_root"] / self.profile["native"]["geometry"]["grid_dict.npy"],
                                           mmap_mode="r", allow_pickle=False)
            point = self.native_grid[int(field)]
            ra, dec = math.degrees(float(point["ra"])), math.degrees(float(point["dec"]))
        if name not in self.sky:
            request = dict(ra_deg=ra, dec_deg=dec, window_start=self.start, window_end=self.end,
                           min_altitude_deg=self.inst["min_altitude_deg"], max_altitude_deg=self.inst["max_altitude_deg"])
            self.sky[name] = _RequestSky(self.location, request, self.inst)
        return dict(target_id=name, object_name=_command_name(target), optional_temp_id=name, program="temp",
                    ra_deg=ra, dec_deg=dec, seconds=target["exposure_seconds"], boundary_temp=True)

    def _block_start(self, shutters, earliest):
        """Find the earliest start fitting every shutter at its fixed offset."""
        start = earliest
        while True:
            for visit, offset in shutters:
                desired = start + offset
                stamp = self.sky[visit["target_id"]].next_start(desired, visit["seconds"])
                if stamp is None:
                    return None
                if stamp > desired:
                    # Postpone the whole block and recheck previously tested members.
                    start += stamp - desired
                    break
            else:
                return start

    def _fit(self, slot, visits, measure):
        """Replay a whole boundary, including readout, slews, filter changes and both shutter ends."""
        prior, right, opening, closing = slot
        previous, cursor = prior, opening
        route = []
        angle = changes = 0
        for _, members in groupby(visits, key=_block_key):
            shutters = []
            for visit in members:
                setup, slew, filters = _transition(previous, visit, self.inst)
                if not shutters:
                    earliest = cursor + timedelta(seconds=setup)
                    offset = timedelta(0)
                else:
                    offset += timedelta(seconds=previous["seconds"] + setup)
                shutters.append((visit, offset))
                angle += slew
                changes += filters
                previous = visit
            start = self._block_start(shutters, earliest)
            if start is None or (measure and start > max(earliest, closing)):
                return None, "visibility"
            for visit, offset in shutters:
                stamp = start + offset
                cursor = stamp + timedelta(seconds=visit["seconds"])
                route.append(dict(visit, start=stamp, end=cursor))
        setup, slew, filters = _transition(previous, right, self.inst)
        finish = cursor + timedelta(seconds=setup)
        # Native CSVs carry JD as float64 (~40 microseconds per ULP at JD 2460000).
        # Compare complete handoffs at this precision without relaxing shutter windows.
        jd_tolerance = timedelta(microseconds=50)
        if finish > self.end + jd_tolerance or (not measure and finish > closing + jd_tolerance):
            return None, "insufficient_boundary_time"
        # Reservations buy exposure and setup, never a long wait for visibility.
        delay = (finish - closing).total_seconds() if finish > closing + jd_tolerance else 0.
        return (route, delay, changes + filters, angle + slew), None

    def _matching_science(self, periods, row, field):
        if field is None:
            return None
        sky = self.sky[row["target_id"]]
        return next((r for p in periods for r in p["rows"]
                     if r.get("program") == "WF" and not r.get("optional_temp_id")
                     and re.fullmatch(rf"WF{field}sci(?:-\d+)?", r["object_name"])
                     and r["band"] == row["band"] and r["seconds"] == row["seconds"]
                     and _arc(r["ra_deg"], r["dec_deg"], row["ra_deg"], row["dec_deg"]) <= 1 / 3600
                     and sky.next_start(r["start"], r["seconds"]) == r["start"]), None)

    def _pending_blocks(self, project, periods, measure):
        members = {}
        for target in project:
            for band, outcome in target["bands"].items():
                if target.get("cadence_minutes"):
                    if outcome["status"] == "omitted" and not measure:
                        outcome["boundary_reason"] = "native_repeating_cadence"
                    continue
                group = target.get("legacy_group")
                key = (group if group is not None else target["target_id"], band)
                members.setdefault(key, []).append(target)

        pending = []
        for (_, band), targets in members.items():
            missing = [target for target in targets if target["bands"][band]["status"] == "omitted"]
            if not missing:
                continue
            if len(missing) != len(targets):
                if not measure:
                    for target in missing:
                        target["bands"][band]["boundary_reason"] = "group_already_partially_scheduled"
                continue
            block = [dict(self._source(target), band=band) for target in targets]
            if len(block) > 1:
                for visit in block:
                    visit["legacy_group"] = targets[0]["legacy_group"]
            else:
                # A single ordinary WF command can also fulfil an unbound temp visit.
                matching = self._matching_science(periods, block[0], targets[0]["field_id"])
                if matching:
                    if not measure:
                        outcome = targets[0]["bands"][band]
                        outcome.update(status="covered_by_science", native_reason=outcome.pop("reason", None),
                                       boundary_reason="matching_WF_command",
                                       science_object=matching["object_name"], science_open_utc=matching["start"].isoformat())
                    continue
            pending.append(block)

        def deadline(block):
            windows = (self.sky[row["target_id"]].windows for row in block)
            deadlines = [spans[-1][1] if spans else self.end for spans in windows]
            return min(deadlines), block[0]["target_id"], block[0]["band"]

        return sorted(pending, key=deadline)

    def apply(self, candidate, *, measure=False):
        loaded, result, reports = candidate
        project = reports["night-plan.json"]["optional_temp"]
        if not project:
            return {}
        periods = result["periods"]
        slots = {}
        for i in range(len(periods) + 1):
            left, right = periods[i - 1] if i else {}, periods[i] if i < len(periods) else {}
            if {left.get("kind"), right.get("kind")}.isdisjoint({"WF", "DH"}):
                continue
            a = left["rows"][-1] if left else None
            b = right["rows"][0] if right else None
            slots[i] = (a, b, _close(a) if a else self.start, b["start"] if b else self.end)
        routes = {i: [] for i in slots}
        costs = {i: (0, _transition(a, b, self.inst)[2], _transition(a, b, self.inst)[1])
                 for i, (a, b, _, _) in slots.items()}
        outcomes = {t["target_id"]: t["bands"] for t in project}
        pending = self._pending_blocks(project, periods, measure)
        while pending:
            deferred = []
            for block in pending:
                best = None
                failures = Counter()
                for i, slot in slots.items():
                    route = routes[i]
                    for j in range(len(route) + 1):
                        if 0 < j < len(route) and _block_key(route[j - 1]) == _block_key(route[j]):
                            continue
                        attempt = [*route[:j], *block, *route[j:]]
                        placed, reason = self._fit(slot, attempt, measure)
                        if not placed:
                            failures[reason] += 1
                            continue
                        rows, delay, filters, angle = placed
                        old_delay, old_filters, old_angle = costs[i]
                        lowest_altitude = min(self.sky[row["target_id"]].altitude(row[shutter])
                                              for row in rows[j:j + len(block)] for shutter in ("start", "end"))
                        additional_seconds = round(delay - old_delay, 3)
                        # A group that needs more time before a science period can
                        # instead reserve a whole block after WF or DH has observed.
                        follows_science = i > 0 and periods[i - 1]["kind"] in {"WF", "DH"}
                        extend_before_science = len(block) > 1 and additional_seconds > 0 and not follows_science
                        score = (extend_before_science, additional_seconds, filters - old_filters,
                                 round(angle - old_angle, 6), -lowest_altitude, i, j)
                        if best is None or score < best[0]:
                            best = score, i, rows, (delay, filters, angle)
                if best:
                    _, i, routes[i], costs[i] = best
                else:
                    deferred.append(block)
                    if not measure:
                        reason = (",".join(sorted(failures)) or "no_WF_or_DH_boundary")
                        if any(not self.sky[row["target_id"]].windows for row in block):
                            reason = "no_observable_interval"
                        if len(block) > 1:
                            reason = "whole_group_unplaced:" + reason
                        for row in block:
                            outcomes[row["target_id"]][row["band"]]["boundary_reason"] = reason
            # A later block can remove a filter change or create a closer handoff.
            if len(deferred) == len(pending):
                break
            pending = deferred

        if measure:
            gaps = Counter()
            for i in slots:
                if costs[i][0] > 0:
                    next_science = next((p for p in periods[i:] if str(p["id"]).isdigit()), None)
                    boundary = int(next_science["id"]) if next_science else len(loaded["periods"])
                    gaps[boundary] += math.ceil(costs[i][0])
            return dict(gaps)

        combined = []
        for i in range(len(periods) + 1):
            if routes.get(i):
                rows = routes[i]
                label = f"temp/project/{i}"
                a, b, _, _ = slots[i]
                for n, row in enumerate(rows):
                    previous = rows[n - 1] if n else a
                    following = rows[n + 1] if n + 1 < len(rows) else b
                    outcome = outcomes[row["target_id"]][row["band"]]
                    outcome.pop("boundary_reason", None)
                    outcome.update(status="scheduled", native_reason=outcome.pop("reason", None), placement="auto",
                                   visits=[dict(period=len(combined), row=n, object_name=row["object_name"],
                                                open_utc=row["start"].isoformat(), boundary=i,
                                                previous_pointing=_pointing(previous), next_pointing=_pointing(following),
                                                incoming_deg=_leg(previous, row), outgoing_deg=_leg(row, following),
                                                open_altitude_deg=self.sky[row["target_id"]].altitude(row["start"]),
                                                close_altitude_deg=self.sky[row["target_id"]].altitude(row["end"]),
                                                after_period=periods[i - 1]["id"] if i else None,
                                                before_period=periods[i]["id"] if i < len(periods) else None)])
                combined.append(dict(id=label, kind="temp", boundary=i, rows=rows))
            if i < len(periods):
                combined.append(periods[i])
        result["periods"] = combined
        comparison = reports["comparison.json"]
        comparison.update(compare(loaded, result, self.profile, self.start, self.end, self.inst))
        # Native visit indices refer to the science scaffold. Publish all indices in the final output frame.
        by_key = {}
        for no, period in enumerate(combined):
            for n, row in enumerate(period["rows"]):
                if row.get("optional_temp_id"):
                    by_key.setdefault((row["optional_temp_id"], row["band"]), []).append((no, n))
        for target in project:
            for band, outcome in target["bands"].items():
                for visit, (no, n) in zip(outcome.get("visits", []), by_key.get((target["target_id"], band), [])):
                    visit.update(period=no, row=n)
        return {}
