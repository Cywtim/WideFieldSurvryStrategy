"""Convert scheduled groups and independent pointings into shutter sequences."""

import os
import re
from itertools import groupby

import numpy as np
import pandas as pd
from scipy.spatial import KDTree
from astropy.coordinates import AltAz, SkyCoord, get_body, get_sun
from astropy.time import Time, TimeDelta


class SequenceWriter:
    def __init__(self, runtime, geometry, wf_cadence=None):
        self.runtime = runtime
        self.geometry = geometry
        self.wf_cadence = wf_cadence
        self._monthly_provisional = set()
        self.command_alt_limits = None
        self.pair_retry_margin = 0
        self._retry_band_active = None
        self._pair_retry = None

    def local_to_utc(self, time0, deltatime=TimeDelta(8 * 60 * 60, format="sec")):
        return time0 - deltatime

    @staticmethod
    def _native_table(rows, hmsdms=False):
        obs_seq = np.array(rows, dtype=object, copy=True)
        for i in range(len(obs_seq)):
            obs_seq[i][0] = Time(obs_seq[i][0], format="jd")
            obs_seq[i][1] = obs_seq[i][1] / np.pi * 180
            total_hours = obs_seq[i][1] / 15
            hours = int(total_hours)
            total_minutes = (total_hours - hours) * 60
            minutes = int(total_minutes)
            seconds = (total_minutes - minutes) * 60
            if hmsdms:
                obs_seq[i][1] = str(hours) + "h" + str(minutes) + "m" + str(seconds) + "s"
            else:
                obs_seq[i][1] = str(hours) + ":" + str(minutes) + ":" + str(seconds)
            obs_seq[i][2] = obs_seq[i][2] / np.pi * 180
            value = float(obs_seq[i][2])
            degrees = int(abs(value))
            minutes_value = (abs(value) - degrees) * 60
            minutes = int(minutes_value)
            seconds = (minutes_value - minutes) * 60
            sign = "-" if np.signbit(value) else ""
            if hmsdms:
                obs_seq[i][2] = f"{sign}{degrees}d{minutes}m{seconds}s"
            else:
                obs_seq[i][2] = f"{sign}{degrees}:{minutes}:{seconds}"
        obs_seq = obs_seq[:, [8, 0, 1, 2, 3, 9, 4, 11, 10, 5, 6, 7]]
        return pd.DataFrame(data=obs_seq)

    def npy2csv(self, file_path, csv_path, hmsdms=False):
        rows = np.load(file_path, allow_pickle=True)
        if len(rows) == 0:
            return
        self._native_table(rows, hmsdms).to_csv(f"{file_path[:-4]}.csv")
        df = pd.read_csv(f"{file_path[:-4]}.csv")
        df = df.drop(columns=["9", "10", "11"], axis=1)
        df.to_csv(csv_path)

    def regular_wf_visits(self, rows):
        """Read WF science identities from native rows, excluding extras with the same names."""
        for row in rows:
            if 0 <= int(row[6]) < self.runtime.wf_count:
                match = re.fullmatch(r"WF(\d+)sci", str(row[8]))
                if match:
                    yield int(match[1]), str(row[3])

    def _retained_pass_visits(self, rows, period):
        """Predict which ordinary WF rows from a finished filter pass survive command checks."""
        rows = [r for r in rows if 0 <= int(r[6]) < self.runtime.wf_count
                and r[0] + TimeDelta(float(r[9]), format="sec") <= self.runtime.dawn_utc]
        if rows and self.command_alt_limits is not None:
            native = self._native_table(rows)
            native.columns = native.columns.map(str)
            native["1"] = [float(r[0].jd) for r in rows]
            commands = self.geometry.sci_dither_new(native)
            keep, _ = self.geometry.wide_command_mask(commands, [r[6] for r in rows],
                                                     self.command_alt_limits, period)
            rows = [r for r, ok in zip(rows, keep) if ok]
        return self.regular_wf_visits(rows)

    def _pair_retry_fields(self, band, groups, provisional):
        """Return eligible, unvisited partners in this period's WF groups."""
        cadence = self.wf_cadence
        if cadence is None or band not in cadence.pair_bands:
            return set()
        other = next(b for b in cadence.pair_bands if b != band)
        visited = cadence.committed.union(provisional)
        return {int(f) for g in groups for f in self.runtime.groups[g]
                if (int(f), other) in visited and (int(f), band) not in visited
                and cadence.status(f, band)[1] > 0}

    def _nightly_retry_allowed(self, band, provisional):
        """In soft monthly mode, retry only the less-observed paired filter."""
        cadence = self.wf_cadence
        if cadence.monthly_counts is not None:
            return True
        other = next(b for b in cadence.pair_bands if b != band)
        visits = cadence.committed.union(provisional)
        return sum(b == band for _, b in visits) < sum(b == other for _, b in visits)

    def _pair_retry_ready(self, time_now, exp_time):
        """Stop the final pass only when allowed partners can fill the retry time."""
        retry = self._pair_retry
        if retry is None or retry["stopped"]:
            return bool(retry and retry["stopped"])
        remaining = (retry["end"].jd - time_now.jd) * 86400
        # Reserve a filter change and a group setup for every candidate group.
        slots = int((remaining - 300 - retry["overhead"] * len(retry["groups"])
                     - self.pair_retry_margin * (exp_time + 17)) // (exp_time + 17))
        if slots < 1:
            return False
        provisional = set(self._monthly_provisional)
        fields = self._pair_retry_fields(retry["band"], retry["groups"], provisional)
        allowed = 0
        for field in sorted(fields):
            if (self._nightly_retry_allowed(retry["band"], provisional)
                    and self.wf_cadence.monthly_visit_allowed(field, retry["band"], provisional)):
                provisional.add((field, retry["band"]))
                allowed += 1
                if allowed >= slots:
                    retry["stopped"] = True
                    return True
        return False

    def _retry_pairs(self, rows, time_now, time_end, period, groups, band,
                     sci_region, band_region, job, exp_time, dither, log_folder, overhead):
        """Recheck paired WF visits after later-band credits; never replay extras."""
        provisional = set(self._retained_pass_visits(rows, period))
        self._monthly_provisional = set(provisional)
        fields = self._pair_retry_fields(band, groups, provisional)
        if (not fields or not self._nightly_retry_allowed(band, provisional)
                or not any(self.wf_cadence.monthly_visit_allowed(f, band, provisional) for f in fields)):
            return rows, time_now
        if rows and str(rows[-1][3]) != band:
            time_now += TimeDelta(300, format="sec")
        for group, selected in self.wf_cadence.pass_runs(groups, self.runtime.groups, band, provisional):
            members = fields.intersection(self.runtime.groups[group])
            if selected is not None:
                members.intersection_update(selected)
            if not members:
                continue
            time_now += TimeDelta(overhead, format="sec")
            if time_now + TimeDelta(exp_time, format="sec") > time_end:
                break
            chosen_dither = dither
            if chosen_dither is None:
                history = pd.read_csv(f"{log_folder}/sci_summary_{band}.csv")
                count = int(history[history["group"] == group].iloc[:, 1:].sum(axis=1).iloc[0])
                chosen_dither = "d" if count % 2 == 0 else "no_d"
            _, illuminated = self.geometry.get_moon_phase(time_now)
            self._retry_band_active = band
            added, time_now = self._science_tiles(
                [], time_now, group, band, time_end - TimeDelta(exp_time, format="sec"),
                sci_dither=chosen_dither, exp_time=exp_time, job=job,
                pre_region=sci_region, band_region=band_region,
                moon_dist=30 if illuminated > 0.5 else 25,
                selected_fields=members, provisional=provisional)
            self._retry_band_active = None
            rows.extend(added)
            provisional.update(self._retained_pass_visits(added, period))
            self._monthly_provisional = set(provisional)
        return rows, time_now

    def region_condition(self, condition_list):
        if len(condition_list) != 2:
            raise ValueError("Input must be a 2-element list")
        a, b = condition_list
        if not (
            (a is None or isinstance(a, (int, float)))
            and (b is None or isinstance(b, (int, float)))
        ):
            raise ValueError("Elements must be numbers or `None`")
        if a is None and b is None:
            return lambda x: False
        return lambda x: (a is None or x > a) and (b is None or x < b)

    def adding_extra_pointing_radec(
        self,
        obs_seq,
        time_now,
        filter_id,
        ra,
        dec,
        obstime=90,
        delta_extra=17,
        extra_job="WF",
        extra_radec2id=0,
        extra_overhead=None,
        alt_gate=None,
    ):
        _ov = delta_extra if extra_overhead is None else extra_overhead
        altaz_frame = AltAz(obstime=time_now, location=self.runtime.location)
        Alt_now_tile1 = (
            SkyCoord(ra, dec, frame="cirs", unit="rad").transform_to(altaz_frame).alt.deg
        )
        moon_coords = get_body("moon", time_now)
        moon_coords = SkyCoord(
            ra=moon_coords.ra.rad, dec=moon_coords.dec.rad, frame="cirs", unit="rad"
        )
        sun_coords = get_sun(time_now)
        sun_coords = SkyCoord(
            ra=sun_coords.ra.rad, dec=sun_coords.dec.rad, frame="cirs", unit="rad"
        )
        moon_pha = sun_coords.separation(moon_coords).degree
        separation_moon_object = (
            SkyCoord(ra, dec, frame="cirs", unit="rad").separation(moon_coords).degree
        )
        altaz_frame = AltAz(obstime=time_now, location=self.runtime.location)
        if extra_radec2id == 0:
            Alt_now_tile1 = (
                SkyCoord(ra, dec, frame="cirs", unit="rad").transform_to(altaz_frame).alt.deg
            )
            if alt_gate is not None and (not alt_gate[0] <= Alt_now_tile1 <= alt_gate[1]):
                return (obs_seq, time_now)
            obs_seq.append(
                [
                    time_now,
                    ra,
                    dec,
                    filter_id,
                    Alt_now_tile1,
                    -1,
                    -1,
                    moon_pha,
                    f"{extra_job}",
                    obstime,
                    separation_moon_object,
                    "no_d",
                ]
            )
            time_now += TimeDelta(obstime + _ov, format="sec")
            return (obs_seq, time_now)
        else:
            ra_list = self.runtime.grid_dict["ra"]
            dec_list = self.runtime.grid_dict["dec"]
            points = np.column_stack((ra_list, dec_list))
            tree = KDTree(points)
            _, indices = tree.query([ra, dec], k=extra_radec2id)
            ra_list = self.runtime.grid_dict["ra"][indices]
            dec_list = self.runtime.grid_dict["dec"][indices]
            for i in range(len(ra_list)):
                Alt_now_tile1 = (
                    SkyCoord(ra_list[i], dec_list[i], frame="cirs", unit="rad")
                    .transform_to(altaz_frame)
                    .alt.deg
                )
                if alt_gate is not None and (not alt_gate[0] <= Alt_now_tile1 <= alt_gate[1]):
                    continue
                obs_seq.append(
                    [
                        time_now,
                        ra_list[i],
                        dec_list[i],
                        filter_id,
                        Alt_now_tile1,
                        -1,
                        -1,
                        moon_pha,
                        f"{extra_job}",
                        obstime,
                        separation_moon_object,
                        "no_d",
                    ]
                )
                time_now += TimeDelta(obstime + _ov, format="sec")
        return (obs_seq, time_now)

    def adding_extra_pointing_target(
        self,
        obs_seq,
        time_now,
        filter_id,
        target_id,
        job="sci",
        obstime=90,
        delta_extra=17,
        extra_job="WF",
        extra_overhead=None,
        alt_gate=None,
    ):
        _ov = delta_extra if extra_overhead is None else extra_overhead
        ra, dec = np.array(
            [self.runtime.grid_dict["ra"][target_id], self.runtime.grid_dict["dec"][target_id]]
        )
        altaz_frame = AltAz(obstime=time_now, location=self.runtime.location)
        Alt_now_tile1 = (
            SkyCoord(ra, dec, frame="cirs", unit="rad").transform_to(altaz_frame).alt.deg
        )
        moon_coords = get_body("moon", time_now)
        moon_coords = SkyCoord(
            ra=moon_coords.ra.rad, dec=moon_coords.dec.rad, frame="cirs", unit="rad"
        )
        sun_coords = get_sun(time_now)
        sun_coords = SkyCoord(
            ra=sun_coords.ra.rad, dec=sun_coords.dec.rad, frame="cirs", unit="rad"
        )
        moon_pha = sun_coords.separation(moon_coords).degree
        separation_moon_object = (
            SkyCoord(ra, dec, frame="cirs", unit="rad").separation(moon_coords).degree
        )
        altaz_frame = AltAz(obstime=time_now, location=self.runtime.location)
        Alt_now_tile1 = (
            SkyCoord(ra, dec, frame="cirs", unit="rad").transform_to(altaz_frame).alt.deg
        )
        if alt_gate is not None and (not alt_gate[0] <= Alt_now_tile1 <= alt_gate[1]):
            return (obs_seq, time_now)
        obs_seq.append(
            [
                time_now,
                ra,
                dec,
                filter_id,
                Alt_now_tile1,
                -1,
                -1,
                moon_pha,
                f"{extra_job}",
                obstime,
                separation_moon_object,
                "no_d",
            ]
        )
        time_now += TimeDelta(obstime + _ov, format="sec")
        return (obs_seq, time_now)

    def _science_tiles(
        self,
        obs_seq,
        time_now,
        id_now,
        filter_id,
        time_end,
        sci_dither,
        exp_time,
        job,
        pre_region,
        band_region,
        moon_dist,
        alt_low=None,
        alt_up=None,
        DW="WF",
        selected_fields=None,
        provisional=(),
    ):
        """Traverse a group in the telescope's alternating grid-row order."""
        if time_now > time_end:
            return obs_seq, time_now
        deep = DW == "DHugr"
        members = {int(tile) for tile in self.runtime.groups[id_now]}
        if selected_fields is not None:
            members.intersection_update(selected_fields)
        order = self.runtime.active
        center = self.runtime.grid_dict[self.runtime.centers[id_now]]
        if deep:
            active = set(order)
            order = list(order) + [
                tile for tile in self.runtime.groups[id_now] if tile not in active
            ]
        else:
            alt_low, alt_up = self.wide_altitude
            frame = AltAz(obstime=time_now, location=self.runtime.location)
            transit_ra = SkyCoord(alt=90, az=0, frame=frame, unit="deg").icrs.ra.rad
            if (center["dec"] > np.deg2rad(30)) == (center["ra"] > transit_ra):
                order = order[::-1]
        if isinstance(band_region, dict):
            band_region = band_region.get(id_now, [[None, None], [None, None]])
        ra_masks, dec_masks = zip(
            *[
                (self.region_condition(r[0]), self.region_condition(r[1]))
                for r in (pre_region, band_region)
            ]
        )
        row_count = 0
        row_length = 0
        visits = [(i, tile) for i, tile in enumerate(order) if tile in members]
        if not deep and self.wf_cadence is not None:
            visits = self.wf_cadence.ranked_visits(visits, filter_id, provisional)
        previous_index = -2
        for i, tile in visits:
            if (self._retry_band_active == filter_id
                    and not self._nightly_retry_allowed(filter_id, self._monthly_provisional)):
                break
            if not deep and self._pair_retry is not None and self._pair_retry_ready(time_now, exp_time):
                break
            if (not deep and self.wf_cadence is not None and not self.wf_cadence.monthly_visit_allowed(
                    tile, filter_id, getattr(self, "_monthly_provisional", set()))):
                continue
            starts_row = i != previous_index + 1
            previous_index = i
            if time_now > time_end:
                break
            point = self.runtime.grid_dict[tile]
            ra, dec = point["ra"], point["dec"]
            if any(mask(ra) for mask in ra_masks) or any(mask(dec) for mask in dec_masks):
                continue
            sky = SkyCoord(ra, dec, frame="cirs", unit="rad")
            frame = AltAz(obstime=time_now, location=self.runtime.location)
            altitude = sky.transform_to(frame).alt.deg
            if not alt_low <= altitude <= alt_up:
                continue
            if starts_row:
                row_count += 1
                if row_count % 2 == 0 and row_length:
                    # The camera follows a snake path. Preserve increasing shutter times.
                    stamps = [row[0] for row in obs_seq[-row_length:]]
                    obs_seq[-row_length:] = reversed(obs_seq[-row_length:])
                    for entry, stamp in zip(obs_seq[-row_length:], stamps):
                        entry[0] = stamp
                row_length = 0
            moon = get_body("moon", time_now)
            moon_pos = SkyCoord(moon.ra.rad, moon.dec.rad, frame="cirs", unit="rad")
            separation = sky.separation(moon_pos).degree
            if separation < moon_dist:
                continue
            sun = get_sun(time_now)
            sun_pos = SkyCoord(sun.ra.rad, sun.dec.rad, frame="cirs", unit="rad")
            phase = sun_pos.separation(moon_pos).degree
            field_id = self.geometry.radec_to_id([ra, dec])
            obs_seq.append(
                [
                    time_now,
                    ra,
                    dec,
                    filter_id,
                    altitude,
                    self.runtime.centers[id_now],
                    id_now,
                    phase,
                    f"{DW}{field_id}{job}",
                    exp_time,
                    separation,
                    sci_dither,
                ]
            )
            if not deep and self.wf_cadence is not None:
                self._monthly_provisional.add((int(tile), filter_id))
            row_length += 1
            time_now += TimeDelta(exp_time + 17, format="sec")
        return obs_seq, time_now

    def _emit_cadence(
        self,
        obs_seq,
        time_now,
        filter_id,
        cadence,
        delta_extra,
        time_end=None,
        alt_low=28,
        alt_up=80,
        extra_overhead=None,
        period=None,
    ):
        for ent in cadence:
            if ent[0] is None:
                continue
            if ent[0] <= time_now:
                if time_end is not None and time_now.jd > time_end.jd:
                    ent[0] = None
                    continue
                _, ra_c, dec_c, exp_c, name_c, dt_c, stop_c = ent
                if self.extra_visibility is not None and name_c in self.extra_visibility.target_limits:
                    overhead = delta_extra if extra_overhead is None else extra_overhead
                    obs_seq, time_now = self.extra_visibility.emit(
                        self, obs_seq, time_now, min(time_end, stop_c) if time_end is not None else stop_c,
                        filter_id, {"extra_radec": [[ra_c], [dec_c]]}, [name_c], [exp_c], None,
                        None, overhead, period,
                    )
                    nxt = time_now + dt_c
                    ent[0] = nxt if nxt <= stop_c else None
                    continue
                altaz_c = AltAz(obstime=time_now, location=self.runtime.location)
                alt_c = (
                    SkyCoord(ra_c, dec_c, frame="cirs", unit="rad").transform_to(altaz_c).alt.deg
                )
                if alt_low <= alt_c <= alt_up:
                    obs_seq, time_now = self.adding_extra_pointing_radec(
                        obs_seq,
                        time_now,
                        filter_id,
                        ra_c,
                        dec_c,
                        obstime=exp_c,
                        extra_radec2id=0,
                        delta_extra=delta_extra,
                        extra_job=name_c,
                        extra_overhead=extra_overhead,
                    )
                    nxt = time_now + dt_c
                else:
                    nxt = time_now + dt_c
                ent[0] = nxt if nxt <= stop_c else None
        return (obs_seq, time_now)

    def generate_DH_segments_list(
        self,
        segments,
        time_start,
        time_end,
        save_path,
        time_res=TimeDelta(5, format="sec"),
        sci_region=[[None, None], [None, None]],
        sci_job="sci",
        sci_dither=None,
        dh_exp_time=60,
        group_overhead=30,
        filter_change=300,
        sci_log_folder=None,
    ):
        if sci_log_folder is None:
            sci_log_folder = os.path.join(self.runtime.data, "sci_list")
        obs_seq = []
        time_now = time_start + time_res
        prev_filter = None
        prev_group = None
        for id_now, filter_id in segments:
            id_now = int(id_now)
            if time_now.jd > time_end.jd:
                break
            if prev_filter is not None and filter_id != prev_filter:
                time_now += TimeDelta(filter_change, format="sec")
            if prev_group is not None and id_now != prev_group:
                time_now += TimeDelta(group_overhead, format="sec")
            if sci_dither is None:
                log_file = f"{sci_log_folder}/sci_summary_{filter_id}.csv"
                df_log = pd.read_csv(log_file)
                sum_log = int(df_log[df_log["group"] == id_now].iloc[:, 1:].sum(axis=1).iloc[0])
                sci_dither_id = "d" if sum_log % 2 == 0 else "no_d"
            else:
                sci_dither_id = sci_dither
            mp, mr = self.geometry.get_moon_phase(time_now)
            moon_coords = get_body("moon", time_now)
            moon_coords = SkyCoord(
                ra=moon_coords.ra.rad, dec=moon_coords.dec.rad, frame="cirs", unit="rad"
            )
            ra_all, dec_all = self.geometry.group_to_radec(id_now)
            separation_moon_object = (
                SkyCoord(ra_all, dec_all, frame="cirs", unit="rad").separation(moon_coords).degree
            )
            exp_time = dh_exp_time
            _dh_moon_exp = max(10, int(round(dh_exp_time / 2.0)))
            if mr > 0.8:
                moon_dist = 10
                if separation_moon_object < 20:
                    exp_time = _dh_moon_exp
            elif mr > 0.5:
                moon_dist = 10
                if separation_moon_object < 20:
                    exp_time = _dh_moon_exp
            else:
                moon_dist = 1
                if separation_moon_object < 5:
                    exp_time = _dh_moon_exp
            obs_seq_id, time_now_new = self._science_tiles(
                obs_seq,
                time_now,
                id_now,
                filter_id,
                time_end,
                pre_region=sci_region,
                job=sci_job,
                sci_dither=sci_dither_id,
                exp_time=exp_time,
                DW="DHugr",
                band_region=[[None, None], [None, None]],
                alt_low=20,
                alt_up=80,
                moon_dist=moon_dist,
            )
            obs_seq = obs_seq_id
            time_now = time_now_new
            prev_filter = filter_id
            prev_group = id_now
        retry = self._pair_retry
        self._pair_retry = None
        if retry is not None:
            obs_seq, time_now = self._retry_pairs(
                obs_seq, time_now, time_end, period, retry["groups"], retry["band"],
                sci_region, id_sci_region.get(retry["band"], [[None, None], [None, None]]),
                sci_job, sci_exp_time, sci_dither, sci_log_folder, group_overhead)
        for i in range(len(obs_seq)):
            altaz_frame = AltAz(obstime=obs_seq[i][0], location=self.runtime.location)
            obs_seq[i][4] = (
                SkyCoord(obs_seq[i][1], obs_seq[i][2], frame="cirs", unit="rad")
                .transform_to(altaz_frame)
                .alt.deg
            )
        rows = [
            row
            for row in obs_seq
            if row[0] + TimeDelta(float(row[9]), format="sec") <= self.runtime.dawn_utc
        ]
        np.save(save_path, np.asarray(rows, dtype=object))
        return obs_seq

    def generate_WF_list(
        self,
        list_file,
        band_order,
        time_start,
        time_end,
        save_path,
        time_res=TimeDelta(600, format="sec"),
        sci_region=[[None, None], [None, None]],
        sci_job="sci",
        sci_exp_time=30,
        sci_dither=None,
        dh_exp_time=60,
        sci_log_folder=None,
        id_sci_region={
            "r": [[None, None], [None, None]],
            "g": [[None, None], [None, None]],
            "u": [[None, None], [None, None]],
        },
        extra_obstime=90,
        extra_radec2id=0,
        delta_extra=17,
        extra_job="WF",
        extra_overhead=None,
        extra_radec_after=None,
        extra_target_after=None,
        extra_job_after=None,
        extra_obstime_after=None,
        extra_must=None,
        extra_must_after=None,
        extra_groups=None,
        extra_groups_after=None,
        period=None,
        cadence=None,
        group_overhead=30,
        group_usable_from=None,
        single_band_groups=None,
        single_band_window_weight=None,
    ):
        if sci_log_folder is None:
            sci_log_folder = os.path.join(self.runtime.data, "sci_list")
        obs_seq = []
        time_now = time_start + time_res
        order_list = np.sort(list(band_order.keys()))
        _single_done = set()
        # Reserve the one-pass groups for their most time-sensitive filter. If
        # that filter cannot execute, the following filters may still try.
        provisional = set()
        self._monthly_provisional = set()
        self._pair_retry = None
        paired_passes = bool(self.wf_cadence is not None and self.wf_cadence.pair_bands
                             and set(band_order.values()) == set(self.wf_cadence.pair_bands))
        if paired_passes:
            single_band_groups = None
        preferred_pass = {}
        for group in single_band_groups or ():
            weights = (single_band_window_weight or {}).get(int(group), {})
            def band_priority(key):
                band = band_order[key]
                coverage = self.wf_cadence.group_priority(self.runtime.groups[group], [band]) if self.wf_cadence else ()
                return weights.get(band, 0), coverage
            preferred_pass[int(group)] = max(order_list, key=band_priority)

        def _emit_extra_block(
            obs_seq, time_now, filter_id, _blk, _alt_gate, _job, _obstime, _must=None, groups=None
        ):
            if self.extra_visibility is not None:
                overhead = float(delta_extra if extra_overhead is None else extra_overhead)
                return self.extra_visibility.emit(
                    self,
                    obs_seq,
                    time_now,
                    time_end,
                    filter_id,
                    _blk,
                    _job,
                    _obstime,
                    _must,
                    groups,
                    overhead,
                    period,
                )
            if len(_blk["extra_radec"]) > 0:
                ra_l, dec_l = _blk["extra_radec"]
            else:
                ra_l = []
                dec_l = []
            _n_req = len(ra_l) + len(_blk.get("extra_target") or [])
            if _must is not None and any((bool(x) for x in _must)) and (_n_req > 0):
                _exps_b = list(_obstime) if hasattr(_obstime, "__len__") else [_obstime] * _n_req
                _exps_b = [float(x) for x in _exps_b[:_n_req]]
                _ov_b = float(extra_overhead if extra_overhead is not None else 17)
                _need_b = sum(_exps_b) + len(_exps_b) * _ov_b
                _left_b = float((Time(time_end) - Time(time_now)).sec)
                if _left_b < _need_b + 5:
                    return (obs_seq, time_now)
            if isinstance(_job, str):
                for i in range(len(ra_l)):
                    if time_now.jd > time_end.jd:
                        break
                    if hasattr(_obstime, "__iter__"):
                        eobstime = _obstime[i]
                    else:
                        eobstime = _obstime
                    ra = ra_l[i]
                    dec = dec_l[i]
                    obs_seq, time_now = self.adding_extra_pointing_radec(
                        obs_seq,
                        time_now,
                        filter_id,
                        ra,
                        dec,
                        obstime=eobstime,
                        extra_radec2id=extra_radec2id,
                        delta_extra=delta_extra,
                        extra_job=_job,
                        extra_overhead=extra_overhead,
                        alt_gate=_alt_gate,
                    )
            else:
                for i in range(len(ra_l)):
                    if time_now.jd > time_end.jd:
                        break
                    if hasattr(_obstime, "__iter__"):
                        eobstime = _obstime[i]
                    else:
                        eobstime = _obstime
                    ra = ra_l[i]
                    dec = dec_l[i]
                    obs_seq, time_now = self.adding_extra_pointing_radec(
                        obs_seq,
                        time_now,
                        filter_id,
                        ra,
                        dec,
                        obstime=eobstime,
                        extra_radec2id=extra_radec2id,
                        delta_extra=delta_extra,
                        extra_job=_job[i],
                        extra_overhead=extra_overhead,
                        alt_gate=_alt_gate,
                    )
            target_id_list = _blk["extra_target"]
            if isinstance(_job, str):
                for i in range(len(target_id_list)):
                    if time_now.jd > time_end.jd:
                        break
                    if hasattr(_obstime, "__iter__"):
                        eobstime = _obstime[i]
                    else:
                        eobstime = _obstime
                    obs_seq, time_now = self.adding_extra_pointing_target(
                        obs_seq,
                        time_now,
                        filter_id,
                        target_id_list[i],
                        obstime=eobstime,
                        delta_extra=delta_extra,
                        extra_job=_job,
                        extra_overhead=extra_overhead,
                        alt_gate=_alt_gate,
                    )
            else:
                for i in range(len(target_id_list)):
                    if time_now.jd > time_end.jd:
                        break
                    if hasattr(_obstime, "__iter__"):
                        eobstime = _obstime[i + len(ra_l)]
                    else:
                        eobstime = _obstime
                    obs_seq, time_now = self.adding_extra_pointing_target(
                        obs_seq,
                        time_now,
                        filter_id,
                        target_id_list[i],
                        obstime=eobstime,
                        delta_extra=delta_extra,
                        extra_job=_job[i + len(ra_l)],
                        extra_overhead=extra_overhead,
                        alt_gate=_alt_gate,
                    )
            return (obs_seq, time_now)

        _n_bands = max(1, len(order_list))
        _ov_r = float(extra_overhead if extra_overhead is not None else 17)
        _ex_need_band = 0.0
        for _exps_ in (extra_obstime, extra_obstime_after):
            _e_list = (
                list(_exps_)
                if hasattr(_exps_, "__len__")
                else [_exps_] if _exps_ is not None else []
            )
            _ex_need_band += sum((float(x) for x in _e_list)) + len(_e_list) * _ov_r
        _extra_reserved = (
            _ex_need_band > 0 and extra_must is not None and any((bool(x) for x in extra_must))
        )
        for key in order_list:
            if paired_passes and key == order_list[-1]:
                retry_band = band_order[order_list[0]]
                retry_groups = [g for g in list_file[retry_band]["sci"] if g < self.runtime.wf_count]
                self._pair_retry = dict(band=retry_band, groups=retry_groups,
                                        end=time_end, overhead=group_overhead, stopped=False)
            pass_start = len(obs_seq)
            filter_id = band_order[key]
            if _extra_reserved:
                _idx_b = list(order_list).index(key)
                _reserve_s = (_n_bands - 1 - _idx_b) * (_ex_need_band + 300.0)
                _te_sci = Time(float(time_end.jd) - _reserve_s / 86400.0, format="jd")
                if float(_te_sci.jd) < float(time_now.jd):
                    _te_sci = Time(time_now)
            else:
                _te_sci = time_end
            if paired_passes:
                remaining = len(order_list) - list(order_list).index(key)
                available = max(0, (time_end.jd - time_now.jd)*86400 - 300*(remaining-1))
                paired_end = Time(time_now.jd + available/remaining/86400, format="jd")
                if paired_end.jd < _te_sci.jd:
                    _te_sci = paired_end
            if filter_id in id_sci_region.keys():
                band_sci_region = id_sci_region[filter_id]
            else:
                band_sci_region = [[None, None], [None, None]]
            if key != 0:
                time_now += TimeDelta(300, format="sec")
            obs_seq, time_now = _emit_extra_block(
                obs_seq,
                time_now,
                filter_id,
                list_file[band_order[key]],
                None,
                extra_job,
                extra_obstime,
                extra_must,
                extra_groups,
            )
            if group_usable_from:
                _now_jd = float(time_now.jd)
                _sci = list(list_file[band_order[key]]["sci"])
                _delay = {
                    int(g): max(
                        0.0, (float(group_usable_from.get(int(g), _now_jd)) - _now_jd) * 1440.0
                    )
                    for g in _sci
                }
                _sorted = sorted(_sci, key=lambda g: _delay[int(g)])
                if [int(x) for x in _sorted] != [int(x) for x in _sci]:
                    list_file[band_order[key]]["sci"] = _sorted
            groups = [g for g in list_file[filter_id]["sci"]
                      if g not in preferred_pass or (g not in _single_done and key >= preferred_pass[g])]
            runs = [(g, None) for g in groups]
            if self.wf_cadence is not None and all(g < self.runtime.wf_count for g in groups):
                runs = []
                # Preserve the native visibility order for groups that open later.
                for _, available in groupby(groups, key=lambda g: _delay[g] if group_usable_from else 0):
                    runs.extend(self.wf_cadence.pass_runs(list(available), self.runtime.groups, filter_id, provisional))
            for id_now, selected_fields in runs:
                if self._pair_retry is not None and self._pair_retry["stopped"]:
                    break
                if time_now.jd > _te_sci.jd:
                    break
                time_now += TimeDelta(group_overhead, format="sec")
                if sci_dither is None:
                    log_file = f"{sci_log_folder}/sci_summary_{filter_id}.csv"
                    df_log = pd.read_csv(log_file)
                    sum_log = df_log[df_log["group"] == id_now].iloc[:, 1:].sum(axis=1)
                    sum_log = int(sum_log.iloc[0])
                    if sum_log % 2 == 0:
                        sci_dither_id = "d"
                    else:
                        sci_dither_id = "no_d"
                else:
                    sci_dither_id = sci_dither
                obs_seq_id = []
                mp, mr = self.geometry.get_moon_phase(time_now)
                moon_coords = get_body("moon", time_now)
                moon_coords = SkyCoord(
                    ra=moon_coords.ra.rad, dec=moon_coords.dec.rad, frame="cirs", unit="rad"
                )
                ra_all, dec_all = self.geometry.group_to_radec(id_now)
                separation_moon_object = (
                    SkyCoord(ra_all, dec_all, frame="cirs", unit="rad")
                    .separation(moon_coords)
                    .degree
                )
                if id_now < self.runtime.wf_count:
                    exp_time = sci_exp_time
                    if mr > 0.8:
                        moon_dist = 30
                    elif mr > 0.5:
                        moon_dist = 30
                    else:
                        moon_dist = 25
                    obs_seq_id, time_now_new = self._science_tiles(
                        obs_seq_id,
                        time_now,
                        id_now,
                        filter_id,
                        _te_sci,
                        pre_region=sci_region,
                        job=sci_job,
                        sci_dither=sci_dither_id,
                        exp_time=exp_time,
                        band_region=band_sci_region,
                        moon_dist=moon_dist,
                        selected_fields=selected_fields,
                        provisional=provisional,
                    )
                    if (
                        single_band_groups
                        and int(id_now) in single_band_groups
                        and (len(obs_seq_id) > 0)
                    ):
                        _single_done.add(int(id_now))
                    time_now = time_now_new
                    obs_seq = obs_seq + obs_seq_id
                else:
                    exp_time = dh_exp_time
                    _dh_moon_exp = max(10, int(round(dh_exp_time / 2.0)))
                    if mr > 0.8:
                        moon_dist = 10
                        if separation_moon_object < 20:
                            exp_time = _dh_moon_exp
                    elif mr > 0.5:
                        moon_dist = 10
                        if separation_moon_object < 20:
                            exp_time = _dh_moon_exp
                    else:
                        moon_dist = 1
                        if separation_moon_object < 5:
                            exp_time = _dh_moon_exp
                    obs_seq_id, time_now_new = self._science_tiles(
                        obs_seq_id,
                        time_now,
                        id_now,
                        filter_id,
                        _te_sci,
                        pre_region=sci_region,
                        job=sci_job,
                        sci_dither=sci_dither_id,
                        exp_time=exp_time,
                        DW="DHugr",
                        band_region=band_sci_region,
                        alt_low=20,
                        alt_up=80,
                        moon_dist=moon_dist,
                    )
                    if (
                        single_band_groups
                        and int(id_now) in single_band_groups
                        and (len(obs_seq_id) > 0)
                    ):
                        _single_done.add(int(id_now))
                    time_now = time_now_new
                    obs_seq = obs_seq + obs_seq_id
                if cadence is not None:
                    obs_seq, time_now = self._emit_cadence(
                        obs_seq,
                        time_now,
                        filter_id,
                        cadence,
                        delta_extra,
                        _te_sci,
                        extra_overhead=extra_overhead,
                        period=period,
                    )
            if (
                extra_radec_after
                and len(extra_radec_after[0]) > 0
                or (extra_target_after and len(extra_target_after) > 0)
            ):
                obs_seq, time_now = _emit_extra_block(
                    obs_seq,
                    time_now,
                    filter_id,
                    {
                        "extra_radec": extra_radec_after if extra_radec_after else [[], []],
                        "extra_target": extra_target_after if extra_target_after else [],
                    },
                    (28, 80),
                    extra_job_after,
                    extra_obstime_after,
                    extra_must_after,
                    extra_groups_after,
                )
            blk = list_file[band_order[key]]
            block_has_content = (
                len(blk["sci"]) > 0
                or len(blk["new"]) > 0
                or len(blk["extra_target"]) > 0
                or (len(blk["extra_radec"]) > 0 and len(blk["extra_radec"][0]) > 0)
                or any((len(r) > 0 for r in (blk["repair"], blk["repair_sci"])))
            )
            if cadence is not None and block_has_content:
                obs_seq, time_now = self._emit_cadence(
                    obs_seq,
                    time_now,
                    filter_id,
                    cadence,
                    delta_extra,
                    _te_sci,
                    extra_overhead=extra_overhead,
                    period=period,
                )
            if self.wf_cadence is not None and self.wf_cadence.coverage_bands and key != order_list[-1]:
                provisional.update(self._retained_pass_visits(obs_seq[pass_start:], period))
                self._monthly_provisional = set(provisional)
        retry = self._pair_retry
        self._pair_retry = None
        if retry is not None:
            obs_seq, time_now = self._retry_pairs(
                obs_seq, time_now, time_end, period, retry["groups"], retry["band"],
                sci_region, id_sci_region.get(retry["band"], [[None, None], [None, None]]),
                sci_job, sci_exp_time, sci_dither, sci_log_folder, group_overhead)
        for i in range(len(obs_seq)):
            altaz_frame = AltAz(obstime=obs_seq[i][0], location=self.runtime.location)
            Alt_now_tile = (
                SkyCoord(obs_seq[i][1], obs_seq[i][2], frame="cirs", unit="rad")
                .transform_to(altaz_frame)
                .alt.deg
            )
            obs_seq[i][4] = Alt_now_tile
        rows = [
            row
            for row in obs_seq
            if row[0] + TimeDelta(float(row[9]), format="sec") <= self.runtime.dawn_utc
        ]
        np.save(save_path, np.asarray(rows, dtype=object))
