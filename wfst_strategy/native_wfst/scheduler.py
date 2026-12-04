"""WFST wide and deep field selection and period scheduling."""

from collections import Counter
import json
import os
import re
from datetime import datetime, timedelta
from pathlib import Path
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import AltAz, SkyCoord, get_body
from astropy.time import Time, TimeDelta
import matplotlib.pyplot as plt
from .extra_visibility import ExtraVisibility
from .geometry import Geometry
from .sequence import SequenceWriter
from .time_reference import terrestrial_time

RA_RANGE = None
REPEAT_POWER = 2
REPEAT_YESTERDAY_BOOST = 4.0
REPEAT_FLOOR = 0.02
MONTHLY_RECENCY_WEIGHT = 0.2
PERIOD_HOURS = 1.2


def _monthly_group_priorities(balance, filters):
    """Rank groups by the expected change in their rolling inter-filter coverage range."""
    if balance is None:
        return None
    selected = [band for band in filters if band in balance["bands"]]
    if not selected:
        return None

    priorities = {}
    for group, coverage in balance["group_coverage"].items():
        after = [value + (1 if band in selected else 0) for band, value in coverage.items()]
        current_range = max(coverage.values()) - min(coverage.values())
        range_reduction = current_range - (max(after) - min(after))
        mean_coverage = sum(coverage.values()) / len(coverage)
        # A full visit reducing the spread by one has triple the weight of a neutral visit.
        # Prefer less-observed groups when the expected reduction is comparable.
        priorities[int(group)] = 3 ** range_reduction / (1 + mean_coverage) ** 0.25
    return priorities


class AutoSurvey:
    """Build one night from one prepared telescope layout and its observing history."""

    def __init__(
        self,
        runtime,
        band_order={0: "r", 1: "g"},
        DH_band_order={},
        DH_group_num=4,
        start_time=None,
        end_time=None,
        extra_id=[],
        extra_name=[],
        extra_exp=30,
        extra_over_time=60,
        extra_first_segment=False,
        extra_segment_minutes=120,
        extra_when=None,
        extra_must=None,
        exgroups=[],
        log_folder=None,
        ra_range=None,
        extra_group=None,
        extra_cadence=None,
        extra_dist=None,
        group_overhead=30,
        period_hours=PERIOD_HOURS,
        sweep_mode=True,
        sweep_window=(1.5, 3.0, 6.0),
        sweep_dir=-1,
        sweep_max_jumps=None,
        alt_upper_sci=70,
        alt_lower_sci=36,
        alt_lower_tile=33,
        alt_upper_tile=77,
        alt_lower_res=30,
        lookahead_gate=True,
        lookahead_max_delay=180,
        period_max_hours=None,
        single_band_per_night=1,
        dh_exp_time=60,
        dh_per_period=2,
        dh_alt_min=50,
        dh_with_extras=False,
        dh_mirror_bands=True,
        dh_filter_change=300,
        dh_filters=None,
        wf_exp_time=30,
        reserved_gaps=None,
        ex_alt_limits=None,
        wf_alt_limits=None,
        optional_temp=(),
        temp_alt_limits=None,
        wf_balance=None,
        wf_cadence=None,
    ):
        self.runtime = runtime
        self.reserved_gaps = {}
        for boundary, seconds in (reserved_gaps or {}).items():
            index, duration = int(boundary), float(seconds)
            if index < 0 or float(boundary) != index or not np.isfinite(duration) or duration < 0:
                raise ValueError(
                    "Reserved gaps require a nonnegative period boundary and finite duration"
                )
            self.reserved_gaps[index] = duration
        self.reserved_intervals = {}
        self.geometry = Geometry(runtime)
        self.wf_alt_limits = tuple(map(float, wf_alt_limits)) if wf_alt_limits is not None else None
        if self.wf_alt_limits is not None:
            low, high = self.wf_alt_limits
            if not -90 <= low < high <= 90:
                raise ValueError("WF altitude limits must be increasing degrees within [-90, 90]")
        self.wf_omissions = []
        self.sequence = SequenceWriter(runtime, self.geometry, wf_cadence)
        self.sequence.command_alt_limits = self.wf_alt_limits
        self.optional_temp = {}
        for target in optional_temp:
            field = target["field_id"]
            if field is not None and not 0 <= field < len(runtime.grid_dict):
                raise ValueError(f"{target['target_id']}: field {field} is outside the WFST grid")
            self.optional_temp[target["target_id"]] = dict(target, checks=[], bands={})
        self.temp_alt_limits = temp_alt_limits if temp_alt_limits is not None else (28, 80)
        target_limits = {name: self.temp_alt_limits for name in self.optional_temp}
        self.sequence.extra_visibility = (
            ExtraVisibility(ex_alt_limits, runtime.location, target_limits) if ex_alt_limits is not None else None
        )
        self.ex_omissions = (
            self.sequence.extra_visibility.omissions if ex_alt_limits is not None else []
        )
        self.catalog_groups = {}
        for i, name in enumerate(extra_name):
            if name in self.optional_temp:
                continue
            group = extra_group[i] if extra_group is not None else None
            key = (group, None) if group is not None else (None, i)
            self.catalog_groups.setdefault(key, []).append(str(name))
        self.grid_dict = runtime.grid_dict
        self.id_centers_2layer = runtime.centers
        self.set_2layer = runtime.groups
        self.act_set = runtime.active
        self.location = runtime.location
        self.id_centers_DH = runtime.centers[runtime.wf_count :]
        self.dh_filters = tuple(dh_filters or ())
        self.wf_filters = tuple(band_order.values())
        self.wf_group_cadence = {}
        self.wf_pass_size = {}
        self.wf_window_weight = {}
        if wf_cadence is not None:
            for group in range(runtime.wf_count):
                visits = [(field, band) for field in runtime.groups[group] for band in self.wf_filters]
                ranks = [wf_cadence.status(field, band)[1] for field, band in visits]
                repeated = sum(rank > 0 and wf_cadence.spatial_repeat(field, band)
                               for (field, band), rank in zip(visits, ranks))
                by_band = {b: wf_cadence.window_weight(runtime.groups[group], b) for b in self.wf_filters}
                self.wf_window_weight[group] = by_band
                # Finite-window visits will expire. Count the actual opportunities so an
                # arbitrarily large overdue backlog does not mask an entire due group.
                # A repeated field in another band loses half a within-tier point.
                # A full priority step and the separate window weights still take precedence.
                mean_rank = (sum(ranks) - 0.5 * repeated) / len(ranks) if ranks else 0
                self.wf_group_cadence[group] = sum(by_band.values()) + mean_rank
                self.wf_pass_size[group] = sum(rank > 0 for rank in ranks) / len(self.wf_filters)
        self.wf_monthly_priority = _monthly_group_priorities(wf_balance, self.wf_filters)
        self.wf_exp_time = float(wf_exp_time)
        self.completed = Counter()
        if log_folder is None:
            log_folder = os.path.join(self.runtime.data, "sci_list")
        start_time = Time(start_time, format="iso", scale="utc")
        end_time = Time(end_time, format="iso", scale="utc")
        self.start_time = start_time
        self.end_time = end_time
        self.current_time = start_time
        self.runtime.dawn_utc = end_time - TimeDelta(8 * 3600, format="sec")
        self.update_path = None
        self.updatepath = None
        self.period_files = []
        if (Time(self.end_time) - Time(self.start_time)).value <= 0:
            raise ValueError("The end time must be later than the start time")
        self.extra_id = np.empty(len(extra_id), dtype=object)
        self.extra_id[:] = list(extra_id)
        if hasattr(extra_exp, "__iter__"):
            if len(extra_exp) == len(extra_id):
                self.extra_exp = np.array(extra_exp)
            else:
                raise ValueError("The length of extra id and extra exposure must be equal!")
        else:
            self.extra_exp = extra_exp
        self.extra_over_time = extra_over_time
        self.extra_first_segment = bool(extra_first_segment)
        self.extra_segment_minutes = float(extra_segment_minutes)
        _to_after = lambda _x: (
            _x
            if isinstance(_x, bool)
            else str(_x).strip().lower() in ("after", "a", "true", "1", "post")
        )
        if extra_when is None:
            _w = [False] * len(self.extra_id)
        elif hasattr(extra_when, "__len__") and (not isinstance(extra_when, str)):
            _w = [_to_after(x) for x in extra_when]
            _w = (_w + [False] * len(self.extra_id))[: len(self.extra_id)]
        else:
            _w = [_to_after(extra_when)] * len(self.extra_id)
        self.extra_when = list(_w)
        if extra_must is None:
            _m = [False] * len(self.extra_id)
        elif hasattr(extra_must, "__len__") and (not isinstance(extra_must, str)):
            _m = [bool(x) for x in extra_must]
            _m = (_m + [False] * len(self.extra_id))[: len(self.extra_id)]
        else:
            _m = [bool(extra_must)] * len(self.extra_id)
        self.extra_must = list(_m)
        self.required = Counter(
            (str(name), b) for name, must in zip(extra_name, _m) if must for b in self.wf_filters
        )
        if len(extra_id) == len(extra_name):
            self.extra_name = np.array(extra_name)
        else:
            raise ValueError("The length of extra id and extra name must be equal!")
        self._group_history = {}
        self.log_folder = log_folder
        self.ra_range = ra_range
        self.extra_group = extra_group
        self.extra_cadence = extra_cadence
        raw_dist = extra_dist
        if raw_dist is None or (hasattr(raw_dist, "__len__") and len(raw_dist) == 0):
            raw_dist = [1.5] * len(extra_id)
        elif isinstance(raw_dist, (int, float)):
            raw_dist = [raw_dist] * len(extra_id)
        self.extra_dist = (list(raw_dist) + [1.5] * len(extra_id))[: len(extra_id)]
        self.group_overhead = group_overhead
        self.period_hours = period_hours
        self.alt_upper_sci = alt_upper_sci
        self.alt_lower_sci = alt_lower_sci
        self.alt_lower_tile = alt_lower_tile
        self.alt_upper_tile = alt_upper_tile
        self.sequence.wide_altitude = (alt_lower_tile, alt_upper_tile)
        self.alt_lower_res = alt_lower_res
        self.lookahead_gate = lookahead_gate
        self.lookahead_max_delay = lookahead_max_delay
        self.period_max_hours = period_max_hours
        self.single_band_per_night = single_band_per_night
        self.dh_exp_time = dh_exp_time
        self.dh_per_period = 1 if int(dh_per_period) == 1 else 2
        self.dh_alt_min = float(dh_alt_min)
        self.dh_with_extras = bool(dh_with_extras)
        self.dh_mirror_bands = bool(dh_mirror_bands)
        self.dh_filter_change = float(dh_filter_change)
        self._sb_tonight = 0
        self._cover_age_cache = None
        self.group_usable_from = {}
        self._win_profile_cache = {}
        self.sweep_mode = sweep_mode
        self.sweep_window = tuple(sweep_window) if sweep_window else ()
        self.sweep_dir = sweep_dir
        self.sweep_max_jumps = sweep_max_jumps
        self.sweep_cursor_group = None
        self.sweep_jumps = 0
        self.cadence_schedule = self._build_cadence_schedule()
        self.group_ra = self.grid_dict[self.id_centers_2layer]["ra"]
        self.group_dec = self.grid_dict[self.id_centers_2layer]["dec"]
        self.current_group = None
        self.group_ra, self.group_dec = self.group_centers()
        self.visited = [1] * len(self.id_centers_2layer)
        for i in exgroups:
            self.visited[i] = 0
        self.period = 0
        self.band_order = band_order
        self.DH_band_order = DH_band_order
        if len(list(band_order.values())) > 1:
            self.filters = list(band_order.values())[1]
            self.filtere = list(band_order.values())[-1]
        else:
            self.filters = list(band_order.values())[0]
            self.filtere = list(band_order.values())[-1]

    def _build_cadence_schedule(self, alt_low=28, alt_up=80):
        self.cadence_coords = set()
        schedule = []
        spec_list = self.extra_cadence
        if spec_list is None:
            spec_list = []
        if not isinstance(spec_list, (list, tuple, np.ndarray)):
            spec_list = [spec_list]
        for i, spec in enumerate(spec_list):
            if spec is None:
                continue
            if hasattr(spec, "__iter__") and (not isinstance(spec, (str, bytes))):
                spec = list(spec)
                delta = float(spec[0])
                win = spec[1:3] if len(spec) >= 3 else None
            else:
                delta = float(spec)
                win = None
            e = self.extra_id[i]
            if hasattr(e, "__iter__") and (not isinstance(e, (str, bytes, int, np.integer))):
                ra, dec = (float(e[0]), float(e[1]))
            else:
                ra, dec = self.geometry.id_to_radec(int(e))
            self.cadence_coords.add((round(ra, 10), round(dec, 10)))
            name = str(self.extra_name[i]) if i < len(self.extra_name) else "cad"
            if hasattr(self.extra_exp, "__iter__") and i < len(self.extra_exp):
                exp = self.extra_exp[i]
            else:
                exp = self.extra_exp

            def _pj(s0):
                s0 = str(s0)
                if re.match("^\\d{4}-\\d{2}-\\d{2}", s0):
                    return Time(s0, format="iso", scale="utc")
                base = str(self.start_time).split()[0]
                return Time(f"{base} {s0}", format="iso", scale="utc")

            if win and win[0] is not None and (win[1] is not None):
                w0 = _pj(win[0])
                w1 = _pj(win[1])
                if w1 <= w0:
                    w1 = w1 + TimeDelta(1, format="jd")
            else:
                alt_arr, stamp_arr = self.geometry.radec_to_alt(
                    self.start_time, self.end_time, ra, dec, delta=10, iso=True
                )
                alt_arr = np.asarray(alt_arr)
                stamp_arr = np.asarray(stamp_arr)
                low, high = self.temp_alt_limits if name in self.optional_temp else (alt_low, alt_up)
                m = (alt_arr > low) & (alt_arr < high)
                if not m.any():
                    continue
                w0 = Time(str(stamp_arr[m][0]), format="iso", scale="utc")
                w1 = Time(str(stamp_arr[m][-1]), format="iso", scale="utc")
            if w1 <= self.start_time or w0 >= self.end_time:
                continue
            if w0 < self.start_time:
                w0 = self.start_time
            if w1 > self.end_time:
                w1 = self.end_time
            stop_utc = self.sequence.local_to_utc(w1)
            dt = TimeDelta(delta * 60, format="sec")
            schedule.append([self.sequence.local_to_utc(w0), ra, dec, exp, name, dt, stop_utc])
        schedule.sort(key=lambda x: x[0])
        return schedule

    def group_centers(self):
        return self.get_group_centre(slice(None))

    def idset2group(self, idset):
        for index, key in enumerate(self.set_2layer):
            if idset in self.set_2layer[key]:
                return key
        return -1

    def get_group_centre(self, group):
        coords = self.grid_dict[self.id_centers_2layer[group]]
        return coords["ra"], coords["dec"]

    def group_alt_ability(
        self, current_group, current_time, alt_lower=35, alt_upper=70, local2utc=8, delta=60
    ):
        self.current_group = current_group
        if isinstance(current_time, str):
            startl = Time(current_time, format="iso", scale="utc")
        else:
            startl = current_time
        delta = TimeDelta(delta * 60, format="sec")
        endl = startl + delta
        if local2utc:
            startl = self.geometry.local_to_utc(startl, local2utc)
            endl = self.geometry.local_to_utc(endl, local2utc)
        altaz_frame = AltAz(obstime=startl, location=self.location)
        altaz_frame_end = AltAz(obstime=endl, location=self.location)
        set_id = self.id_centers_2layer[current_group]
        ra = self.grid_dict[set_id]["ra"]
        dec = self.grid_dict[set_id]["dec"]
        alt = SkyCoord(ra, dec, frame="cirs", unit="rad").transform_to(altaz_frame).alt.deg
        alt_end = SkyCoord(ra, dec, frame="cirs", unit="rad").transform_to(altaz_frame_end).alt.deg
        alt_tend = alt_end - alt
        if alt < alt_lower:
            alt_ability = 0
            current_alt_ability = alt_ability
            current_alt = alt
            current_alt_tend = alt_tend
            return (current_alt_ability, current_alt, current_alt_tend)
        elif alt > alt_upper:
            alt_ability = 0
            current_alt_ability = alt_ability
            current_alt = alt
            current_alt_tend = alt_tend
            return (current_alt_ability, current_alt, current_alt_tend)
        else:
            alt_mid = (alt_lower + alt_upper) / 2
            alt_half = alt_upper - alt_mid
            alt_ability = (
                (alt_half - np.min([np.abs(alt - alt_mid), alt_half])) * 10 / alt_half + 90
            ) / 100
            alt_ability = alt_ability**1.2
            current_alt_ability = alt_ability
            current_alt = alt
            current_alt_tend = alt_tend
            return (current_alt_ability, current_alt, current_alt_tend)

    def group_moon_ability(self, current_group, current_time, moon_dis=30, local2utc=8):
        if isinstance(current_time, str):
            startl = Time(current_time, format="iso", scale="utc")
        else:
            startl = current_time
        set_id = self.runtime.centers[current_group]
        ra = self.grid_dict[set_id]["ra"]
        dec = self.grid_dict[set_id]["dec"]
        moon_coords = get_body("moon", startl)
        moon_coords = SkyCoord(
            ra=moon_coords.ra.rad, dec=moon_coords.dec.rad, frame="cirs", unit="rad"
        )
        moon = SkyCoord(ra, dec, frame="cirs", unit="rad").separation(moon_coords).degree
        if moon < moon_dis:
            moon_ability = 0
            current_moon_ability = moon_ability
            current_moon = moon
            return (current_moon_ability, current_moon)
        else:
            moon_ability = np.min([(np.max([moon - moon_dis, 0]) * 20 / moon_dis + 80) / 100, 1])
            current_moon_ability = moon_ability
            current_moon = moon
            return (current_moon_ability, current_moon)

    def group_repeatability(self, current_group, logtime=4):
        """Combine the active WF coverage policy with the preceding nights of group history."""
        bands = tuple(self.band_order.values())
        key = (bands, logtime)
        if key not in self._group_history:
            labels = [
                (self.observing_date - timedelta(days=d)).strftime("%y%m%d")
                for d in range(1, logtime + 1)
            ]
            frames = [
                pd.read_csv(Path(self.log_folder) / f"sci_summary_{b}.csv", index_col=0)
                .reindex(columns=labels, fill_value=0)
                .fillna(0)
                for b in bands
            ]
            self._group_history[key] = sum(frames)
        row = self._group_history[key].loc[current_group]
        weights = np.arange(logtime, 0, -1, dtype=float)
        weights[0] *= REPEAT_YESTERDAY_BOOST
        weighted = float(np.dot(row, weights))
        fraction = max(weights.sum() - weighted, 0.0) / weights.sum()
        recent = max(REPEAT_FLOOR, fraction**REPEAT_POWER)
        if self.wf_monthly_priority is None or int(current_group) not in self.wf_monthly_priority:
            return recent, row
        # A recent visit can reduce the monthly priority by at most 20%.
        recent_factor = 1 - MONTHLY_RECENCY_WEIGHT * (1 - recent)
        return self.wf_monthly_priority[int(current_group)] * recent_factor, row

    def group_ra_ability(self, current_group, ra_range=None):
        if ra_range is None:
            ra_range = getattr(self, "ra_range", RA_RANGE)
        if ra_range is None:
            return (1.0, 0.0, True)
        ra_min = float(ra_range[0])
        ra_max = float(ra_range[1])
        ra = float(self.group_ra[current_group])
        width = (ra_max - ra_min) % (2 * np.pi)
        if width == 0.0:
            return (1.0, 0.0, True)
        centre = (ra_min + width / 2) % (2 * np.pi)
        d = (ra - centre + np.pi) % (2 * np.pi) - np.pi
        half = width / 2
        if abs(d) > half:
            return (0.0, abs(d), False)
        ability = 0.9 + 0.1 * (1 - abs(d) / half)
        return (ability, abs(d), True)

    def nearby_group(self, current_group, search=16, return_sets=True):
        centers = np.asarray(self.id_centers_2layer)
        ra_c = np.array([self.runtime.grid_dict[c]["ra"] for c in centers])
        dec_c = np.array([self.runtime.grid_dict[c]["dec"] for c in centers])
        catalog = SkyCoord(ra=ra_c * u.rad, dec=dec_c * u.rad)
        target = SkyCoord(ra=ra_c[current_group] * u.rad, dec=dec_c[current_group] * u.rad)
        sep = target.separation(catalog)
        idx_nearest = np.argsort(sep)[1:search]
        return np.array([self.idset2group(centers[i]) for i in idx_nearest])

    def group_res_time(self, alt_lower=None, alt_upper=None):
        alt_lower = getattr(self, "alt_lower_res", 30) if alt_lower is None else alt_lower
        alt_upper = getattr(self, "alt_upper_tile", 77) if alt_upper is None else alt_upper
        if self.current_alt_tend < 0:
            res = (self.current_alt - alt_lower) / np.abs(self.current_alt_tend)
        else:
            res = (alt_upper - self.current_alt) / np.abs(self.current_alt_tend)
        return res

    def _group_score(self, group, time, alt_lower=35, alt_upper=None, *, use_cadence=True):
        if alt_upper is None:
            alt_upper = getattr(self, "alt_upper_sci", 70)
        alt_ability, alt, alt_tend = self.group_alt_ability(
            group, time, alt_lower=alt_lower, alt_upper=alt_upper
        )
        moon_ability, moon = self.group_moon_ability(group, time)
        repeat_ability, _ = self.group_repeatability(group)
        ra_ability = self.group_ra_ability(group)[0]
        visit = self.visited[group]
        cadence = getattr(self, "wf_group_cadence", {}).get(group, 1) if use_cadence else 1
        ability = alt_ability * moon_ability * repeat_ability * ra_ability * visit * cadence
        if ability > 0.0 and self._group_schedulable(group, time) == 0:
            ability = 0.0
            alt_ability = 0.0
        return (ability, alt_ability, alt, alt_tend, moon_ability, moon, repeat_ability)

    def _group_schedulable(self, group, time, alt_lower=None, alt_upper=None, moon_dis=30):
        if alt_lower is None:
            alt_lower = getattr(self, "alt_lower_tile", 33)
        if alt_upper is None:
            alt_upper = getattr(self, "alt_upper_tile", 77)
        if isinstance(time, str):
            startl = Time(time, format="iso", scale="utc")
        else:
            startl = time
        t_utc = self.geometry.local_to_utc(startl, 8)
        fa = AltAz(obstime=t_utc, location=self.location)
        moon_coords = get_body("moon", t_utc).transform_to(fa)
        n = 0
        for i in self.set_2layer.get(group, []):
            if i not in self.act_set:
                continue
            ra = self.grid_dict[i]["ra"]
            dec = self.grid_dict[i]["dec"]
            pfa = SkyCoord(ra, dec, frame="cirs", unit="rad").transform_to(fa)
            if (
                alt_lower < pfa.alt.deg < alt_upper
                and pfa.separation(moon_coords).degree > moon_dis
            ):
                n += 1
        return n

    def _group_window_profile(
        self, group, t0, t1, step_min=5, alt_low=None, alt_up=None, moon_dis=30
    ):
        if alt_low is None:
            alt_low = getattr(self, "alt_lower_tile", 33)
        if alt_up is None:
            alt_up = getattr(self, "alt_upper_tile", 77)
        if isinstance(t0, str):
            t0 = Time(t0, format="iso", scale="utc")
        if isinstance(t1, str):
            t1 = Time(t1, format="iso", scale="utc")
        key = (int(group), round(float(t0.jd), 6), round(float(t1.jd), 6), step_min)
        cache = getattr(self, "_win_profile_cache", None)
        if cache is None:
            cache = self._win_profile_cache = {}
        if key in cache:
            return cache[key]
        span_min = max(1.0, (float(t1.jd) - float(t0.jd)) * 1440.0)
        n = int(span_min // step_min) + 1
        offs = np.arange(n) * step_min
        tt = Time(float(t0.jd) + offs / 1440.0, format="jd")
        tt_utc = self.geometry.local_to_utc(tt, 8)
        fa = AltAz(obstime=tt_utc, location=self.location)
        moon_cirs = get_body("moon", tt_utc).transform_to("cirs")
        ids = [i for i in self.set_2layer.get(int(group), []) if i in self.act_set]
        if len(ids) == 0:
            prof = dict(
                usable_min=0.0,
                longest_min=0.0,
                delay_min=span_min,
                from_jd=None,
                now_ok=False,
                alt0=np.nan,
                alt_peak=np.nan,
            )
            cache[key] = prof
            return prof
        ra = np.array([self.grid_dict[i]["ra"] for i in ids])
        dec = np.array([self.grid_dict[i]["dec"] for i in ids])
        co = SkyCoord(np.tile(ra, n) * u.rad, np.tile(dec, n) * u.rad, frame="cirs")
        alt = co.transform_to(
            AltAz(obstime=Time(np.repeat(tt_utc.jd, len(ids)), format="jd"), location=self.location)
        ).alt.deg.reshape(n, len(ids))
        sep = co.separation(
            SkyCoord(
                np.repeat(moon_cirs.ra.rad, len(ids)) * u.rad,
                np.repeat(moon_cirs.dec.rad, len(ids)) * u.rad,
                frame="cirs",
            )
        ).deg.reshape(n, len(ids))
        cen = (
            SkyCoord(
                float(self.group_ra[int(group)]),
                float(self.group_dec[int(group)]),
                frame="cirs",
                unit="rad",
            )
            .transform_to(fa)
            .alt.deg
        )
        up_c = getattr(self, "alt_upper_sci", 70)
        ok = ((alt > alt_low) & (alt < alt_up) & (sep > moon_dis)).sum(axis=1) > 0
        ok = ok & (cen > 36.0) & (cen < up_c)
        usable = int(ok.sum()) * step_min
        longest = cur = 0
        for v in ok:
            cur = cur + 1 if v else 0
            longest = max(longest, cur)
        idx = np.where(ok)[0]
        prof = dict(
            usable_min=float(usable),
            longest_min=float(longest * step_min),
            delay_min=float(idx[0] * step_min) if len(idx) else float(span_min),
            from_jd=float(tt[idx[0]].jd) if len(idx) else None,
            now_ok=bool(ok[0]) if len(ok) else False,
            alt0=float(cen[0]),
            alt_peak=float(np.max(cen)),
        )
        cache[key] = prof
        return prof

    def _lookahead_candidates(self, start_time, end_time, exp=30, max_n=3):
        """Find groups whose upper-altitude gate opens during this period."""
        if not getattr(self, "lookahead_gate", False):
            return []
        _save = (
            getattr(self, "current_group", None),
            getattr(self, "current_alt", None),
            getattr(self, "current_alt_tend", None),
        )
        try:
            return self._lookahead_candidates_impl(start_time, end_time, exp=exp, max_n=max_n)
        finally:
            self.current_group, self.current_alt, self.current_alt_tend = _save

    def _lookahead_candidates_impl(self, start_time, end_time, exp=30, max_n=3):
        up_now = getattr(self, "alt_upper_sci", 70)
        out = []
        _cur = {
            int(x)
            for x in np.atleast_1d(np.array(getattr(self, "group_list", []) or [], dtype=object))
        }
        for g in range(self.runtime.wf_count):
            if self.visited[g] == 0 or g in _cur:
                continue
            try:
                aa, alt, _tend = self.group_alt_ability(
                    g, start_time, alt_lower=getattr(self, "alt_lower_sci", 36), alt_upper=90
                )
            except Exception:
                continue
            if not alt > up_now:
                continue
            prof = self._group_window_profile(g, start_time, end_time)
            if prof["now_ok"]:
                continue
            if prof["usable_min"] <= 0:
                continue
            fields_per_pass = getattr(self, "wf_pass_size", {}).get(g, len(self.set_2layer.get(g, [])))
            if fields_per_pass == 0:
                continue
            T1 = fields_per_pass * (exp + 17) / 60.0
            if prof["usable_min"] < T1:
                continue
            if prof["delay_min"] > float(getattr(self, "lookahead_max_delay", 30)):
                continue
            mab, _moon = self.group_moon_ability(g, start_time)
            rab, _ = self.group_repeatability(g)
            ability = 0.5 * mab * rab * self.visited[g] * min(1.0, prof["usable_min"] / (2 * T1))
            ability *= getattr(self, "wf_group_cadence", {}).get(g, 1)
            if ability > 0:
                out.append((g, float(ability), prof))
        quota = getattr(self, "single_band_per_night", 1)
        used = getattr(self, "_sb_tonight", 0)
        if quota is not None:
            left = int(quota) - int(used)
            if left <= 0:
                return []
        else:
            left = max_n
        # A deferred group gets its first feasible filter during sequence generation.
        # Use the regular groups' filter set to estimate its potential coverage gain.
        out.sort(
            key=lambda x: (
                tuple(-v for v in self._wf_group_priority(x[0])),
                -x[1] if self.wf_monthly_priority is not None else 0,
                -self._sb_last_pick_days(x[0]),
                -self._days_since_cover(x[0]),
                x[2]["delay_min"],
                x[0],
            )
        )
        picked = out[: min(max_n, left)]
        out = picked
        self.group_usable_from = {g: p["from_jd"] for g, _a, p in out}
        return out

    def _days_since_cover(self, group):
        cache = getattr(self, "_cover_age_cache", None)
        if cache is None:
            cache = self._cover_age_cache = {}
            bands = sorted(set(list(self.band_order.values()) + ["r", "g", "u"]))
            for b in bands:
                path = os.path.join(self.log_folder, f"sci_summary_{b}.csv")
                if not os.path.exists(path):
                    continue
                try:
                    df = pd.read_csv(path, index_col=0)
                except Exception:
                    continue
                cols = [c for c in df.columns if re.fullmatch("\\d{6}", str(c))]
                for g in df.index:
                    try:
                        row = df.loc[g, cols].to_numpy(dtype=float)
                    except Exception:
                        continue
                    age = 999
                    for k, v in enumerate(row):
                        if v == v and v > 0:
                            age = k
                            break
                    key = int(g)
                    if age < cache.get(key, 999):
                        cache[key] = age
        return cache.get(int(group), 999)

    def _sb_state_file(self):
        return os.path.join(self.runtime.auto, "single_band_state.json")

    def _sb_last_pick_days(self, group):
        cache = getattr(self, "_sb_state_cache", None)
        if cache is None:
            cache = self._sb_state_cache = {}
            try:
                with open(self._sb_state_file()) as f:
                    cache.update({int(k): v for k, v in json.load(f).items()})
            except FileNotFoundError:
                pass
        d = cache.get(int(group))
        if not d:
            return 999
        try:
            last = datetime.strptime(str(d), "%y%m%d")
        except Exception:
            return 999
        today = self.observing_date.datetime
        return max(0, (datetime(today.year, today.month, today.day) - last).days)

    def _sb_remember(self, groups):
        cache = getattr(self, "_sb_state_cache", None) or {}
        today = self.observing_date.datetime
        stamp = f"{today.year % 100:02d}{today.month:02d}{today.day:02d}"
        for g in groups:
            cache[int(g)] = stamp
        self._sb_state_cache = cache
        try:
            os.makedirs(os.path.dirname(self._sb_state_file()), exist_ok=True)
            with open(self._sb_state_file(), "w") as f:
                json.dump({str(k): v for k, v in cache.items()}, f, indent=1)
        except OSError as e:
            raise OSError("Could not save the single-band rotation state") from e

    def _sweep_hourangle(self, group, time):
        if isinstance(time, str):
            startl = Time(time, format="iso", scale="utc")
        else:
            startl = time
        t_utc = self.geometry.local_to_utc(startl, 8)
        lst = (t_utc.sidereal_time("mean", "greenwich").hour + self.location.lon.deg / 15.0) % 24.0
        ra_h = float(self.group_ra[group]) * 12.0 / np.pi
        return (lst - ra_h + 12.0) % 24.0 - 12.0

    def _wf_group_priority(self, group):
        cadence = getattr(getattr(self, "sequence", None), "wf_cadence", None)
        return cadence.group_priority(self.runtime.groups[group], self.wf_filters) if cadence else ()

    def _sweep_pick(self, groups, abilities, time, *, science=True):
        """Choose by score within progressively wider windows ahead of the hour-angle cursor."""
        def pick(indices):
            if not science:
                return max(indices, key=lambda i: abilities[i])
            return max(indices, key=lambda i: (self._wf_group_priority(groups[i]), abilities[i]))

        if len(groups) == 0:
            return 0
        if not getattr(self, "sweep_mode", False):
            return pick(range(len(groups)))
        H = np.array([self._sweep_hourangle(g, time) for g in groups])

        jump = False
        if self.sweep_cursor_group is None:
            pos = pick(np.arange(len(groups)))
        else:
            Hc = self._sweep_hourangle(int(self.sweep_cursor_group), time)
            adv = self.sweep_dir * (H - Hc)
            pos = None
            for W in self.sweep_window:
                idx = np.where((adv > 0) & (adv <= W))[0]
                if len(idx):
                    pos = pick(idx)
                    break
            if pos is None:
                idx = np.where(adv > 0)[0]
                jump = True
                if len(idx):
                    pos = pick(idx)
                else:
                    pos = pick(np.arange(len(groups)))
        g_sel = int(groups[pos])
        key = (round(float(Time(time).jd), 6), g_sel)
        if getattr(self, "_sweep_last", None) == key:
            return pos
        self._sweep_last = key
        if jump:
            self.sweep_jumps += 1
        return pos

    def _sweep_cursor_from_seq(self, seq):
        if not getattr(self, "sweep_mode", False):
            return
        try:
            glist = [int(g) for g in list(self.group_list)]
        except Exception:
            glist = []
        for row in np.array(seq)[::-1]:
            try:
                g = int(row[6])
            except Exception:
                continue
            if g in glist:
                self.sweep_cursor_group = g
                return
        if len(glist):
            self.sweep_cursor_group = glist[-1]

    def initial_group(self, start_time, end_time, *, only_extra=False):
        start_time = Time(start_time, format="iso", scale="utc")
        end_time = Time(end_time, format="iso", scale="utc")
        self.current_time = start_time
        self.end_time = end_time
        alt_initial = []
        alt_list = []
        alt_tend_list = []
        moon_initial = []
        repeat_initial = []
        initial_ability = []
        self.group_list = []
        groups = []
        for i in range(self.runtime.wf_count):
            ability, alt_ability, alt, alt_tend, moon_ability, moon, repeat_ability = (
                self._group_score(i, start_time, alt_lower=getattr(self, "alt_lower_sci", 36),
                                  use_cadence=not only_extra)
            )
            if ability > 0.0:
                groups.append(i)
                alt_initial.append(alt_ability)
                alt_list.append(alt)
                alt_tend_list.append(alt_tend)
                moon_initial.append(moon_ability)
                repeat_initial.append(repeat_ability)
                initial_ability.append(ability)
        if len(initial_ability) == 0:
            return np.array([])
        index = self._sweep_pick(groups, initial_ability, start_time, science=not only_extra)
        self.current_group = groups[index]
        self.current_alt = alt_list[index]
        self.current_alt_tend = alt_tend_list[index]
        self.current_res_time = min(self.group_res_time(), self.period_hours)
        self.group_list.append(self.current_group)
        self.deferred_groups = self._lookahead_candidates(
            start_time, end_time, exp=self.wf_exp_time
        )
        return np.array(initial_ability)

    def get_extra_id(self):
        """Select catalog targets by altitude and distance, keeping linked targets together."""
        set_id = self.id_centers_2layer[self.current_group]
        group_ra = self.grid_dict[set_id]["ra"]
        group_dec = self.grid_dict[set_id]["dec"]
        group_p = SkyCoord(group_ra, group_dec, unit=u.rad)
        extra_temp = []
        for i in range(len(self.extra_id)):
            if hasattr(self.extra_id[i], "__iter__"):
                ra, dec = (self.extra_id[i][0], self.extra_id[i][1])
            else:
                ra, dec = self.geometry.id_to_radec(self.extra_id[i])
            if (
                getattr(self, "cadence_coords", None)
                and (round(ra, 10), round(dec, 10)) in self.cadence_coords
            ):
                continue
            p = SkyCoord(ra, dec, unit=u.rad)
            sep = p.separation(group_p).rad
            altaz_frame = AltAz(
                obstime=self.current_time - timedelta(hours=8), location=self.runtime.location
            )
            Alt_now = SkyCoord(ra, dec, frame="cirs", unit="rad").transform_to(altaz_frame).alt.deg
            name = str(self.extra_name[i])
            low, high = self.temp_alt_limits if name in self.optional_temp else (28, 80)
            _alt_ok = low < Alt_now < high
            if not _alt_ok:
                _w_all = getattr(self, "extra_when", None)
                _is_after = bool(_w_all[i]) if _w_all is not None and i < len(_w_all) else False
                if _is_after:
                    try:
                        _alt_f, _ = self.geometry.radec_to_alt(
                            Time(self.current_time),
                            Time(self.end_time),
                            ra,
                            dec,
                            delta=10,
                            iso=True,
                        )
                        _alt_f = np.asarray(_alt_f, dtype=float)
                        if ((_alt_f > low) & (_alt_f < high)).any():
                            _alt_ok = True
                    except (ValueError, TypeError):
                        pass
            dist_gate = self.extra_dist[i]
            near = dist_gate is None or sep < dist_gate
            if _alt_ok and near:
                extra_temp.append(i)
            if name in self.optional_temp:
                self.optional_temp[name]["checks"].append(
                    dict(period=int(self.period), wf_group=int(self.current_group),
                         utc=(self.current_time - timedelta(hours=8)).iso, altitude_deg=float(Alt_now),
                         altitude_ok=bool(_alt_ok), altitude_limits_deg=[low, high],
                         separation_rad=float(sep), max_separation_rad=dist_gate, separation_ok=bool(near))
                )
        if getattr(self, "extra_group", None) is not None:
            selected = set(extra_temp)
            changed = True
            while changed:
                changed = False
                for i in list(selected):
                    g = self.extra_group[i]
                    if g is None:
                        continue
                    for j in range(len(self.extra_group)):
                        if self.extra_group[j] == g and j not in selected:
                            selected.add(j)
                            changed = True
            extra_temp = sorted(selected)
        for index in extra_temp:
            target = self.optional_temp.get(str(self.extra_name[index]))
            if target and target["checks"]:
                target["checks"][-1]["selected"] = True
        return np.array(extra_temp)

    def one_step_over(self, exp):
        """Fill the period's two-pass budget with the highest-scoring adjacent groups."""
        remaining = (self.end_time - self.current_time).to_value("hour")
        short_period = remaining <= 0.5 or self.current_res_time < 0.5
        clipped = remaining <= 0.5 or (not short_period and self.current_res_time >= remaining)
        if clipped:
            self.current_res_time = min(remaining, self.period_hours)
        overhead = 17 if short_period or clipped else 20
        while self.current_res_time >= 0:
            field_count = self.wf_pass_size.get(self.current_group, len(self.set_2layer[self.current_group]))
            hours = field_count * (exp + overhead) / 3600
            self.current_res_time -= hours
            best = None
            for group in self.nearby_group(self.current_group):
                if group >= self.runtime.wf_count or group in self.group_list:
                    continue
                score, _, altitude, trend, _, _, _ = self._group_score(group, self.current_time)
                if score > 0:
                    key = self._wf_group_priority(group), score
                    if best is None or key > best[0]:
                        best = key, group, altitude, trend
            if best is None:
                break
            _, self.current_group, self.current_alt, self.current_alt_tend = best
            self.group_list.append(self.current_group)
            self.visited[self.current_group] = 0
            self.current_res_time -= hours
        self.group_list = np.asarray(self.group_list, dtype=int)
        return self.group_list

    def one_step_survey(
        self, sci_dither=None, npy_fold=None, csv_fold=None, img_path=None, only_extra=False
    ):
        if npy_fold is None:
            npy_fold = os.path.join(self.runtime.auto, "obs_seq_npy")
        if csv_fold is None:
            csv_fold = os.path.join(self.runtime.auto, "dailyupdate")
        if img_path is None:
            img_path = os.path.join(self.runtime.auto, "dailyimage")
        self._reserve_filter_change(self.band_order[0])
        time_start = Time(self.current_time)
        time_end = Time(self.end_time)
        _pmax = getattr(self, "period_max_hours", None)
        if _pmax:
            _cap = Time(float(time_start.jd) + float(_pmax) / 24.0, format="jd")
            if float(_cap.jd) < float(time_end.jd):
                time_end = _cap
        self.initial_group(self.current_time, self.end_time, only_extra=only_extra)
        if only_extra:
            new_l = np.array([], dtype=int)
            self.group_list = []
            self._oe_saved = {
                _k: {_kk: list(_vv) if isinstance(_vv, list) else _vv for _kk, _vv in _v.items()}
                for _k, _v in self.runtime.list_file.items()
            }
            for _k in self.runtime.list_file:
                self.runtime.list_file[_k]["new"] = []
                self.runtime.list_file[_k]["repair"] = [np.array([]), np.array([])]
                self.runtime.list_file[_k]["repair_sci"] = [[], []]
        else:
            if not self.group_list:
                return False
            new_l = self.one_step_over(exp=self.wf_exp_time)
        _have = {int(x) for x in np.atleast_1d(new_l)}
        _def = (
            []
            if only_extra
            else [
                int(g) for g, _a, _p in getattr(self, "deferred_groups", []) if int(g) not in _have
            ]
        )
        self.single_band_ids = _def
        if _def:
            new_l = np.array(list(np.atleast_1d(new_l)) + _def)
        band_order = self.band_order
        extra_index = self.get_extra_id()
        groups_now = (
            [self.extra_group[int(i)] for i in extra_index]
            if self.extra_group is not None
            else [None] * len(extra_index)
        )
        if len(extra_index) == 0:
            extra_id = []
            extra_name = []
            extra_exp = 30
            self._when_now = []
        elif len(self.extra_id) == 0:
            extra_id = []
            extra_name = []
            extra_exp = 30
            self._when_now = []
        else:
            extra_id = self.extra_id[extra_index]
            extra_name = self.extra_name[extra_index]
            _w_all = list(getattr(self, "extra_when", []) or [])
            _m_all = list(getattr(self, "extra_must", []) or [])
            self._when_now = [bool(_w_all[i]) if i < len(_w_all) else False for i in extra_index]
            self._must_now = [bool(_m_all[i]) if i < len(_m_all) else False for i in extra_index]
            self.extra_when = [
                _w for _i, _w in enumerate(_w_all) if _i not in set((int(x) for x in extra_index))
            ]
            self.extra_must = [
                _m for _i, _m in enumerate(_m_all) if _i not in set((int(x) for x in extra_index))
            ]
            self._req_now = []
            for _k, _i in enumerate([int(x) for x in extra_index]):
                if not self._must_now[_k]:
                    continue
                _exp_i = (
                    self.extra_exp[_i] if hasattr(self.extra_exp, "__len__") else self.extra_exp
                )
                self._req_now.append(
                    {
                        "id": self.extra_id[_i],
                        "name": str(self.extra_name[_i]),
                        "exp": _exp_i,
                        "when": bool(self._when_now[_k]),
                        "must": True,
                        "group": (
                            self.extra_group[_i]
                            if self.extra_group is not None and _i < len(self.extra_group)
                            else None
                        ),
                        "dist": (
                            self.extra_dist[_i]
                            if getattr(self, "extra_dist", None) is not None
                            and _i < len(self.extra_dist)
                            else None
                        ),
                    }
                )
            self.extra_id = list(
                np.delete(np.array(self.extra_id, dtype=object), extra_index, axis=0)
            )
            self.extra_id = np.array(self.extra_id, dtype=object)
            self.extra_name = np.delete(self.extra_name, extra_index)
            if self.extra_group is not None:
                self.extra_group = list(
                    np.delete(np.array(self.extra_group, dtype=object), extra_index)
                )
            if getattr(self, "extra_dist", None) is not None:
                self.extra_dist = list(
                    np.delete(np.array(self.extra_dist, dtype=object), extra_index)
                )
            if hasattr(self.extra_exp, "__iter__"):
                extra_exp = self.extra_exp[extra_index]
                self.extra_exp = np.delete(self.extra_exp, extra_index)
            else:
                extra_exp = self.extra_exp
        _ex_list = list(extra_id) if type(extra_id) is list else list(extra_id.tolist())
        _when = list(getattr(self, "_when_now", []) or [])
        _when = (_when + [False] * len(_ex_list))[: len(_ex_list)]
        _ex_name = (
            list(extra_name) if hasattr(extra_name, "__len__") else [extra_name] * len(_ex_list)
        )
        _ex_exp = list(extra_exp) if hasattr(extra_exp, "__len__") else [extra_exp] * len(_ex_list)
        _must = list(getattr(self, "_must_now", []) or [])
        _must = (_must + [False] * len(_ex_list))[: len(_ex_list)]

        def _pack_extra(after):
            coords, tiles = [], []
            for i, pointing in enumerate(_ex_list):
                if bool(_when[i]) != after:
                    continue
                record = (pointing, str(_ex_name[i]), _ex_exp[i], bool(_must[i]), groups_now[i])
                (coords if isinstance(pointing, (list, tuple, np.ndarray)) else tiles).append(
                    record
                )
            ordered = coords + tiles
            ra_dec = np.transpose([item[0] for item in coords]).tolist() if coords else []
            return (
                ra_dec,
                [int(item[0]) for item in tiles],
                *([item[col] for item in ordered] for col in range(1, 5)),
            )

        _bef_radec, _bef_target, _bef_job, _bef_exp, _bef_must, before_groups = _pack_extra(False)
        _aft_radec, _aft_target, _aft_job, _aft_exp, _aft_must, after_groups = _pack_extra(True)
        if only_extra and len(_bef_exp) + len(_aft_exp) > 0:
            _n_b = max(1, len(band_order))
            _exps = [float(x) for x in list(_bef_exp) + list(_aft_exp)]
            _ov = float(getattr(self, "extra_over_time", 60))
            _need_s = _n_b * (sum(_exps) + len(_exps) * _ov) + 300.0 * max(0, _n_b - 1) + 60.0
            _max_s = float(getattr(self, "extra_segment_minutes", 120)) * 60.0
            if _need_s > _max_s:
                _need_s = _max_s
            _t_need = Time(float(self.current_time.jd) + _need_s / 86400.0, format="jd")
            time_end = (
                _t_need
                if float(_t_need.jd) < float(Time(self.end_time).jd)
                else Time(self.end_time)
            )
        for key in band_order.keys():
            self.runtime.list_file[band_order[key]]["sci"] = sorted(
                new_l, key=lambda group: -self.wf_window_weight.get(group, {}).get(band_order[key], 0))
            self.runtime.list_file[band_order[key]]["extra_target"] = _bef_target
            self.runtime.list_file[band_order[key]]["extra_radec"] = _bef_radec
        time_start = self.sequence.local_to_utc(time_start)
        time_end = self.sequence.local_to_utc(time_end)
        night_label = self.observing_date.strftime("%y%m%d")
        self.npy_path = f"{npy_fold}/obs_seq2layer_{night_label}_{self.period}.npy"
        self.csv_path = f"{csv_fold}/obs_seq2layer_{night_label}_{self.period}.csv"
        self.update_path = f"{csv_fold}/obs_seq2layer_{night_label}_update_{self.period}.csv"
        self.updatepath = f"{csv_fold}/obs_seq2layer_{night_label}_update"
        self.img_path = f"{img_path}/obs_seq2layer_{night_label}_{self.period}.png"
        self.sequence.generate_WF_list(
            self.runtime.list_file,
            band_order=band_order,
            time_start=time_start,
            time_end=time_end,
            save_path=self.npy_path,
            time_res=TimeDelta(5, format="sec"),
            sci_exp_time=self.wf_exp_time,
            sci_dither=sci_dither,
            sci_job="sci",
            id_sci_region=self.runtime.band_regions,
            sci_region=self.runtime.region,
            extra_obstime=_bef_exp,
            extra_radec2id=0,
            extra_job=_bef_job,
            delta_extra=17,
            extra_overhead=getattr(self, "extra_over_time", 60),
            extra_radec_after=_aft_radec,
            extra_target_after=_aft_target,
            extra_job_after=_aft_job,
            extra_obstime_after=_aft_exp,
            extra_must=_bef_must,
            extra_must_after=_aft_must,
            extra_groups=before_groups,
            extra_groups_after=after_groups,
            period=self.period,
            cadence=getattr(self, "cadence_schedule", None),
            group_overhead=self.group_overhead,
            group_usable_from=self.group_usable_from,
            single_band_groups=getattr(self, "single_band_ids", None),
            single_band_window_weight=self.wf_window_weight,
            dh_exp_time=getattr(self, "dh_exp_time", 60),
        )
        if only_extra and getattr(self, "_oe_saved", None) is not None:
            self.runtime.list_file.update(self._oe_saved)
            self._oe_saved = None
        if not os.path.exists(self.npy_path):
            return False
        _seq = np.load(self.npy_path, allow_pickle=True)
        command_frame = None
        if self.wf_alt_limits is not None and len(_seq) and not only_extra:
            command_frame = self._command_frame()
            keep, omitted = self.geometry.wide_command_mask(
                command_frame, _seq[:, 6], self.wf_alt_limits, self.period
            )
            if omitted:
                self.wf_omissions.extend(omitted)
                _seq = _seq[keep]
                np.save(self.npy_path, _seq)
                if len(_seq):
                    self.sequence.npy2csv(self.npy_path, self.csv_path)
                else:
                    Path(self.csv_path).unlink(missing_ok=True)
                    Path(self.npy_path).with_suffix(".csv").unlink(missing_ok=True)
                command_frame = command_frame.iloc[keep].reset_index(drop=True)
                command_frame["Unnamed: 0"] = command_frame.index
        if getattr(self, "_req_now", None):
            _written = [str(r[8]) for r in np.array(_seq, dtype=object)]
            _need_bands = max(1, len(band_order))
            _cnt = {}
            for _n in _written:
                _cnt[_n] = _cnt.get(_n, 0) + 1
            _missing = [q for q in self._req_now if _cnt.get(q["name"], 0) < _need_bands]
            if _missing:
                for q in _missing:
                    _ids = list(self.extra_id) + [q["id"]]
                    _new = np.empty(len(_ids), dtype=object)
                    for _k2, _v2 in enumerate(_ids):
                        _new[_k2] = _v2
                    self.extra_id = _new
                    self.extra_name = np.append(np.atleast_1d(self.extra_name), q["name"])
                    if hasattr(self.extra_exp, "__len__"):
                        self.extra_exp = np.append(np.atleast_1d(self.extra_exp), q["exp"])
                    self.extra_when = list(self.extra_when) + [q["when"]]
                    self.extra_must = list(self.extra_must) + [q["must"]]
                    if self.extra_group is not None:
                        self.extra_group = list(self.extra_group) + [q["group"]]
                    if getattr(self, "extra_dist", None) is not None:
                        self.extra_dist = list(self.extra_dist) + [q["dist"]]
            self._req_now = None
        if len(_seq) == 0:
            return False
        if not only_extra:
            self._sweep_cursor_from_seq(_seq)
            for _g in list(self.group_list):
                self.visited[int(_g)] = 0
        _sb = set(getattr(self, "single_band_ids", []) or [])
        if _sb:
            _gl = {int(x) for x in np.atleast_1d(new_l)}
            _sb_seen = {
                int(r[6])
                for r in np.array(_seq, dtype=object)
                if int(r[6]) in _gl and int(r[6]) in _sb
            }
            for _g in _sb_seen:
                self.visited[int(_g)] = 0
            self._sb_tonight += len(_sb_seen)
            self._sb_remember(_sb_seen)
        return self._finish_period(_seq, command_frame)

    def DH_ability(self):
        DH_time = {}
        _thr = float(getattr(self, "dh_alt_min", 50))
        for id_now in self.id_centers_DH:
            group = self.idset2group(id_now)
            if self.visited[group] == 0:
                continue
            ra = self.runtime.grid_dict[id_now][1]
            dec = self.runtime.grid_dict[id_now][2]
            alt, stamp = self.geometry.radec_to_alt(
                self.start_time, self.end_time, ra, dec, delta=10, iso=True
            )
            stamp = np.array(stamp)
            if (alt > _thr).any():
                stamp_temp = stamp[alt > _thr]
                DH_time[group] = Time(stamp_temp[0])
        DH_time = {k: v for k, v in sorted(DH_time.items(), key=lambda item: item[1])}
        self.DH_time_dict = DH_time
        return DH_time

    def one_step_DH(self, id_now, sci_dither=None, npy_fold=None, csv_fold=None, img_path=None):
        """Generate a deep-field period, optionally reversing filters across adjacent regions."""
        if npy_fold is None:
            npy_fold = os.path.join(self.runtime.auto, "obs_seq_npy")
        if csv_fold is None:
            csv_fold = os.path.join(self.runtime.auto, "dailyupdate")
        if img_path is None:
            img_path = os.path.join(self.runtime.auto, "dailyimage")
        time_start = Time(self.current_time)
        time_end = Time(self.end_time)
        self.initial_group(self.current_time, self.end_time)
        if type(id_now) is int:
            new_l = [id_now]
        else:
            new_l = id_now
        _vals = [self.band_order[k] for k in sorted(self.band_order)]
        if self.DH_band_order:
            if len(_vals) >= 2:
                band_order = {0: _vals[0], 1: self.DH_band_order[0], 2: _vals[1]}
            else:
                band_order = {0: _vals[0], 1: self.DH_band_order[0]}
        else:
            band_order = dict(self.band_order)
        if self.dh_filters:
            requested = list(self.dh_filters)
            native = list(dict.fromkeys(band_order.values()))
            if set(native) != set(requested):
                first = getattr(self, "_last_filter", None)
                if first in requested:
                    idx = requested.index(first)
                    requested = requested[idx:] + requested[:idx]
                native = requested
            band_order = dict(enumerate(native))
        self._reserve_filter_change(band_order[0])
        time_start = Time(self.current_time)
        for key in band_order.keys():
            self.runtime.list_file[band_order[key]]["sci"] = new_l
            if not getattr(self, "dh_with_extras", False):
                self.runtime.list_file[band_order[key]]["extra_target"] = []
                self.runtime.list_file[band_order[key]]["extra_radec"] = []
        time_start = self.sequence.local_to_utc(time_start)
        time_end = self.sequence.local_to_utc(time_end)
        night_label = self.observing_date.strftime("%y%m%d")
        self.npy_path = f"{npy_fold}/obs_seq2layer_{night_label}_{self.period}.npy"
        self.csv_path = f"{csv_fold}/obs_seq2layer_{night_label}_{self.period}.csv"
        self.update_path = f"{csv_fold}/obs_seq2layer_{night_label}_update_{self.period}.csv"
        self.updatepath = f"{csv_fold}/obs_seq2layer_{night_label}_update"
        self.img_path = f"{img_path}/obs_seq2layer_{night_label}_{self.period}.png"
        _bands = [band_order[k] for k in np.sort(list(band_order.keys()))]
        _mirror = bool(getattr(self, "dh_mirror_bands", True)) and len(new_l) >= 2
        if _mirror:
            _segments = []
            for _i, _g in enumerate(new_l):
                _bl = _bands if _i % 2 == 0 else list(reversed(_bands))
                _segments += [(int(_g), _b) for _b in _bl]
            self.sequence.generate_DH_segments_list(
                _segments,
                time_start=time_start,
                time_end=time_end,
                save_path=self.npy_path,
                time_res=TimeDelta(5, format="sec"),
                sci_region=self.runtime.region,
                sci_job="sci",
                sci_dither=sci_dither,
                dh_exp_time=getattr(self, "dh_exp_time", 60),
                group_overhead=self.group_overhead,
                filter_change=getattr(self, "dh_filter_change", 300),
            )
        else:
            self.sequence.generate_WF_list(
                self.runtime.list_file,
                band_order=band_order,
                time_start=time_start,
                time_end=time_end,
                save_path=self.npy_path,
                time_res=TimeDelta(5, format="sec"),
                sci_exp_time=60,
                dh_exp_time=getattr(self, "dh_exp_time", 60),
                sci_dither=sci_dither,
                sci_job="sci",
                id_sci_region=self.runtime.band_regions,
                sci_region=self.runtime.region,
                extra_obstime=30,
                extra_radec2id=0,
                extra_job="WF713sci",
                delta_extra=17,
                extra_overhead=getattr(self, "extra_over_time", 60),
                group_overhead=self.group_overhead,
            )
        return self._finish_period()

    def _command_frame(self):
        self.sequence.npy2csv(self.npy_path, self.csv_path)
        return self.geometry.sci_dither_new(pd.read_csv(self.csv_path))

    def _finish_period(self, exposures=None, frame=None):
        """Write the command CSV and map, then advance through integration and readout."""
        if exposures is None:
            exposures = np.load(self.npy_path, allow_pickle=True)
        if not len(exposures):
            return False
        if frame is None:
            frame = self._command_frame()
        frame[["Unnamed: 0", "0", "1", "2", "3", "4", "5", "6"]].to_csv(self.update_path)
        last = exposures[-1]
        self._last_filter = str(last[3])
        wide = list(self.band_order.values())
        if self._last_filter in wide:
            i = wide.index(self._last_filter)
            wide = wide[i:] + wide[:i]
        self.band_order = dict(enumerate(wide))

        first_utc = exposures[0][0]
        end_utc = last[0] + TimeDelta(float(last[9]), format="sec")
        local_offset = TimeDelta(8 * 3600, format="sec")
        self._last_end = end_utc + local_offset
        self.current_time = self._last_end + TimeDelta(17, format="sec")
        fig, ax = self.geometry.plot_groups_radec(
            exposures[:, 1], exposures[:, 2], edgecolor="r", facecolor="white", alpha=0.1
        )
        self.geometry.add_ecliptic(fig, ax, alpha=0.2)
        ax.set_title(
            f"UTC {first_utc.iso[:19]} to {end_utc.iso[:19]}\n"
            f"Beijing {(first_utc + local_offset).iso[:19]} to {self._last_end.iso[:19]}"
        )
        fig.savefig(self.img_path)
        plt.close(fig)
        self.period_files.append((Path(self.update_path), Path(self.img_path)))
        for index, row in enumerate(exposures):
            target = self.optional_temp.get(str(row[8]))
            if target is not None and int(row[6]) == -1:
                band = target["bands"].setdefault(str(row[3]), dict(status="scheduled", visits=[]))
                band["visits"].append(dict(period=int(self.period), row=index,
                                           object_name=str(frame.iloc[index]["0"]), jd=float(row[0].jd),
                                           exposure_seconds=float(row[9])))
        cadence = self.sequence.wf_cadence
        if cadence is not None and cadence.coverage_bands:
            cadence.committed.update(self.sequence.regular_wf_visits(exposures))
        self.completed.update((str(row[8]), str(row[3])) for row in exposures)
        self.period += 1
        self._apply_reserved_gap()
        return True

    @terrestrial_time()
    def step_over_DW(self):
        """Schedule wide and deep periods in order until the end of the night."""
        self._apply_reserved_gap()
        self.DH_ability()
        _avail = sorted((int(g) for g in self.DH_time_dict.keys()))
        _nper = int(getattr(self, "dh_per_period", 2))
        _nper = 1 if _nper == 1 else 2
        _dh_all = [int(self.idset2group(c)) for c in self.id_centers_DH]
        _blocks = [_dh_all[i : i + 2] for i in range(0, len(_dh_all), 2)]
        if _nper == 2:
            _av_set = set(_avail)
            _batches = [[g for g in blk if g in _av_set] for blk in _blocks]
            _batches = [b for b in _batches if b]
        else:
            _batches = [[g] for g in _avail]
        DH_groups = [list(map(int, b)) for b in _batches]
        DH_times = [min((self.DH_time_dict[g] for g in b)) for b in DH_groups] if DH_groups else []
        if DH_groups:
            _ord = np.argsort([t.jd for t in DH_times])
            DH_groups = [DH_groups[i] for i in _ord]
            DH_times = [DH_times[i] for i in _ord]
        if getattr(self, "extra_first_segment", False) and len(np.atleast_1d(self.extra_id)) > 0:
            self.current_time = Time(self.current_time) + timedelta(seconds=17)
            self.one_step_survey(only_extra=True)
        night_over = False
        while (Time(self.end_time) - Time(self.current_time)).value > 0.003 and (not night_over):
            self.current_time = Time(self.current_time) + timedelta(seconds=17)
            if len(DH_times) == 0:
                while (self.end_time - self.current_time).value > 0.003:
                    self.initial_group(self.current_time, self.end_time)
                    if self.one_step_survey() is False:
                        night_over = True
                        break
            elif self.current_time < DH_times[0]:
                while (DH_times[0] - self.current_time).value > 0.003:
                    self.initial_group(self.current_time, self.end_time)
                    if self.one_step_survey() is False:
                        # All currently usable WF fields can be on cooldown while DH is still due.
                        self.current_time = max(self.current_time, DH_times[0])
                        break
                DH_groups_current = DH_groups[0]
                self.one_step_DH(DH_groups_current)
                DH_groups.pop(0)
                DH_times.pop(0)
            else:
                DH_groups_current = DH_groups[0]
                self.one_step_DH(DH_groups_current)
                DH_groups.pop(0)
                DH_times.pop(0)
        if self.sequence.extra_visibility is not None:
            known = {
                (row["group"], row["band"], tuple(row["targets"])) for row in self.ex_omissions
            }
            for (group, _index), names in self.catalog_groups.items():
                for band in self.wf_filters:
                    expected = Counter((name, band) for name in names)
                    if expected - self.completed and (group, band, tuple(names)) not in known:
                        guard = self.sequence.extra_visibility
                        self.ex_omissions.append(
                            dict(
                                group=group,
                                band=band,
                                targets=names,
                                period=None,
                                reason="not_selected",
                                limits_deg=[guard.low, guard.high],
                                mandatory=bool(expected & self.required),
                            )
                        )
        missing = self.required - self.completed
        if missing:
            names = [f"{name} in {band} ({count})" for (name, band), count in missing.items()]
            raise ValueError("Required EX exposures missing from the night: " + ", ".join(names))
        return 0

    @staticmethod
    def _failed_optional_gates(checks):
        """Explain which preselection conditions failed across all tested science groups."""
        if not checks:
            return "no_candidate_period"
        altitude = any(row["altitude_ok"] for row in checks)
        proximity = any(row["separation_ok"] for row in checks)
        if not altitude and not proximity:
            return "altitude_and_proximity_gates"
        if not altitude:
            return "altitude_gate"
        if not proximity:
            return "proximity_gate"
        return "altitude_and_proximity_never_coincided"

    def optional_results(self):
        """Report actual optional visits separately from science exposures at the same grid field."""
        for name, target in self.optional_temp.items():
            for band in self.wf_filters:
                if band in target["bands"]:
                    continue
                omissions = [issue for issue in self.ex_omissions
                             if name in issue["targets"] and issue["band"] == band]
                if omissions:
                    reason = omissions[0]["reason"]
                elif target.get("native_deferral"):
                    reason = target["native_deferral"]
                elif any(check.get("selected") for check in target["checks"]):
                    reason = "selected_but_no_exposure_written"
                elif target.get("cadence_minutes") is not None:
                    reason = "no_cadence_visit_in_band"
                else:
                    reason = self._failed_optional_gates(target["checks"])
                target["bands"][band] = dict(status="omitted", reason=reason, evidence=omissions)
        return list(self.optional_temp.values())

    def _apply_reserved_gap(self):
        seconds = self.reserved_gaps.get(self.period, 0)
        if seconds and self.period not in self.reserved_intervals:
            opening = self.current_time
            self.current_time = opening + TimeDelta(seconds, format="sec")
            self.reserved_intervals[self.period] = (opening, self.current_time)

    def _reserve_filter_change(self, first_filter):
        if getattr(self, "_last_filter", first_filter) != first_filter:
            self.current_time = max(
                self.current_time, self._last_end + TimeDelta(self.dh_filter_change, format="sec")
            )

    def finalize_night(self, names_file=None, pointing_file=None):
        """Merge only this run's periods and apply the telescope's commanded DH coordinates."""
        if len(self.period_files) != self.period:
            raise ValueError("One or more scheduled periods have no output")
        if not self.period_files:
            return None
        paths = [csv for csv, _ in self.period_files]
        nightly = paths[0].with_name(paths[0].stem.rsplit("_", 1)[0] + ".csv")
        frames = [pd.read_csv(p, dtype=str, keep_default_na=False).iloc[:, 1:] for p in paths]
        pd.concat(frames).to_csv(nightly)
        self.geometry.rename_dh_names_csv(nightly, names_file=names_file)
        stats = self.geometry.retarget_dh_csv(
            nightly, names_file=names_file, pointing_file=pointing_file
        )
        if stats["missed"]:
            raise ValueError(f"{stats['missed']} DH commands have no matching telescope pointing")
        return nightly
