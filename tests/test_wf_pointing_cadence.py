"""Check that logical WF visits remain separate by program, pointing, band and local night."""

import csv
import tempfile
import unittest
from datetime import date, timedelta
from pathlib import Path

from wfst_strategy.native_wfst.wf_cadence import load_cadence, PointingCadence


class WFPointingCadenceTest(unittest.TestCase):
    def test_actual_observing_night_quality_program_and_field_alias(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            profile = {"_root": root, "exposures": "ledger.csv", "timezone": "Asia/Shanghai",
                       "night_boundary_hour": 12, "project": "WFST",
                       "programs": {"WF": {"grid": "wide", "bands": ["r", "u"], "cadence_nights": [3, 4]},
                                    "temp": {"kind": "temp", "bands": ["r"]}}}
            field = dict(program="WF", target_id="source1", field_id="100", grid="wide", grid_version="v2")
            second = dict(field, target_id="source2", field_id="101")
            targets = [field, second, dict(program="temp", target_id="source2")]
            header = ["exposure_id", "program", "target_id", "band", "quality", "observed_at", "seconds",
                      "grid_version"]
            with (root / "ledger.csv").open("w", newline="") as out:
                writer = csv.writer(out)
                writer.writerow(header)
                # 02:00 Beijing on Dec 4 is still Dec 3 observing night.
                writer.writerow(["1", "WF", "source1", "r", "accepted", "2026-12-03T18:00:00Z", 30, "v2"])
                writer.writerow(["2", "WF", "source1", "r", "rejected", "2026-12-03T21:00:00Z", 30, "v2"])
                writer.writerow(["3", "WF", "source1", "u", "rejected", "2026-12-03T19:00:00Z", 30, "v2"])
                writer.writerow(["4", "WF", "source2", "r", "pending", "2026-12-03T19:00:00Z", 30, "v2"])
                writer.writerow(["5", "temp", "source2", "r", "accepted", "2026-12-03T19:00:00Z", 30, ""])
                # Replay must ignore this observation on the planning night.
                writer.writerow(["6", "WF", "source2", "u", "accepted", "2026-12-04T13:00:00Z", 30, "v2"])
            plan = load_cadence(profile, targets, date(2026, 12, 4))
            self.assertEqual(plan.status(100, "r"), ("cooldown", 0))
            self.assertEqual(plan.status(100, "u")[0], "retry")
            self.assertEqual(plan.status(101, "r")[0], "first_visit")
            self.assertEqual(plan.status(101, "u")[0], "first_visit")
            self.assertEqual(plan.observed_yesterday, {100, 101})
            self.assertTrue(plan.spatial_repeat(101, "u"))
            self.assertFalse(plan.spatial_repeat(100, "u"))
            with (root / "ledger.csv").open("a") as out:
                out.write("7,WF,source2,r,accepted,2026-12-03T12:00:00Z,30,v1\n")
            with self.assertRaisesRegex(ValueError, "grid_version mismatch"):
                load_cadence(profile, targets, date(2026, 12, 4))

    def test_window_boundaries_and_retry_precedence_are_per_band(self):
        night = date(2026, 12, 4)
        good = {(age, "r"): night - timedelta(days=age) for age in (1, 2, 3, 4, 5)}
        failed = {(2, "r"): night - timedelta(days=1), (9, "r"): night - timedelta(days=1)}
        plan = PointingCadence([3, 4], night, good, failed, set(range(1, 11)))
        self.assertEqual([plan.status(i, "r")[0] for i in (1, 2, 3, 4, 5, 9, 10)],
                         ["cooldown", "cooldown", "due", "due", "overdue", "retry", "first_visit"])
        order = [(i, f) for i, f in enumerate((10, 2, 5, 1, 9, 3, 4))]
        self.assertEqual([f for _, f in plan.ranked_visits(order, "r")], [4, 3, 9, 5, 10])
        self.assertEqual(plan.ranked_visits(order, "u"), order)
        self.assertEqual(plan.window_weight([f for _, f in order], "r"), 3)
        self.assertEqual(plan.window_weight([f for _, f in order], "u"), 0)

    def test_spatial_choice_crosses_groups_only_at_equal_urgency_and_exempts_retries(self):
        night = date(2026, 12, 4)
        yesterday = night - timedelta(days=1)
        good = {(f, "u"): night - timedelta(days=8) for f in range(1, 7)}
        good[3, "u"] = night - timedelta(days=4)
        good[4, "u"] = yesterday
        good[5, "u"] = night - timedelta(days=4)
        plan = PointingCadence([3, 4], night, good, {(5, "u"): yesterday}, set(range(1, 7)),
                               observed_yesterday={1, 3, 4, 5})
        self.assertTrue(plan.spatial_repeat(1, "u"))
        self.assertFalse(plan.spatial_repeat(5, "u"))
        self.assertEqual(plan.status(4, "u"), ("cooldown", 0))
        order = [(i, f) for i, f in enumerate((1, 2, 3, 4, 5, 6))]
        self.assertEqual([f for _, f in plan.ranked_visits(order, "u")], [5, 3, 2, 6, 1])
        groups = {0: [1, 3, 4], 1: [2, 5, 6]}
        self.assertEqual(plan.pass_runs([0, 1], groups, "u"),
                         [(1, {5}), (0, {3}), (1, {2, 6}), (0, {1})])
        self.assertEqual(plan.pass_runs([1], groups, "u"), [(1, None)])
        self.assertEqual(plan.pass_runs([0], {0: [4]}, "u"), [(0, None)])

    def test_rolling_completion_only_breaks_a_cadence_tie(self):
        night = date(2026, 12, 5)
        day = lambda ago: night - timedelta(days=ago)
        accepted = {(field, "u"): day(35) for field in [1, 2, 3]}
        accepted.update({(1, "g"): day(1), (1, "r"): day(29), (2, "g"): day(2),
                         (2, "r"): day(30), (3, "g"): day(10), (4, "u"): day(4),
                         (5, "u"): day(1)})
        cadence = PointingCadence([3, 4], night, accepted, {(3, "r"): day(1)}, set(range(1, 6)),
                                  observed_yesterday={1}, balance={"bands": list("ugr"), "window_nights": 30})
        self.assertTrue(cadence.completes_coverage(1, "u"))
        self.assertFalse(cadence.completes_coverage(2, "u"))  # Outgoing night
        self.assertFalse(cadence.completes_coverage(3, "u"))  # Rejected r
        self.assertFalse(cadence.completes_coverage(1, "g"))  # Repeat of a present band
        visits = list(enumerate((2, 3, 1, 5, 4)))
        self.assertEqual([f for _, f in cadence.ranked_visits(visits, "u")], [4, 1, 2, 3])
        members = {10: [2, 3], 11: [1, 5], 12: [4]}
        self.assertEqual(cadence.pass_runs([10, 11, 12], members, "u"),
                         [(12, {4}), (11, {1}), (10, {2, 3})])
        self.assertGreater(cadence.group_priority(members[12], "u"), cadence.group_priority(members[11], "u"))
        self.assertGreater(cadence.group_priority(members[11], "u"), cadence.group_priority(members[10], "u"))
        self.assertTrue(cadence.completes_coverage(3, "u", {(3, "r")}))
        self.assertFalse(cadence.completes_coverage(3, "u"))  # A proposed pass is local to its candidate
        cadence.committed.add((3, "r"))
        self.assertTrue(cadence.completes_coverage(3, "u"))
        self.assertEqual(cadence.ranked_visits([(0, 3)], "r"), [])

    def test_prior_pass_only_credits_wf_rows_that_survive_the_command_checks(self):
        from types import SimpleNamespace
        from unittest.mock import Mock
        try:
            from astropy.time import Time
            from wfst_strategy.native_wfst.sequence import SequenceWriter
        except ImportError:
            self.skipTest("requires native astronomy dependencies")
        now = Time("2026-12-05T13:00:00")
        runtime = SimpleNamespace(wf_count=2, dawn_utc=Time("2026-12-05T23:00:00"))
        geometry = Mock()
        writer = SequenceWriter(runtime, geometry)
        writer.command_alt_limits = (33, 77)
        geometry.wide_command_mask.return_value = ([True, False], [])
        def row(field, group, stamp=now):
            return [stamp, .1, .4, "r", 45, 7, group, .1, f"WF{field}sci", 30, 98, "no_d"]
        rows = [row(1, 0), row(2, 0), row(3, -1), row(4, 2), row(5, 0, runtime.dawn_utc)]
        self.assertEqual(list(writer._retained_pass_visits(rows, 0)), [(1, "r")])
        self.assertEqual(geometry.wide_command_mask.call_args.args[1:], ([0, 0], (33, 77), 0))

    def test_real_sequence_skips_only_the_regular_wf_visit_before_allocating_shutter_time(self):
        try:
            import numpy as np
            from astropy import units as u
            from astropy.coordinates import EarthLocation
            from astropy.time import Time
            from types import SimpleNamespace
            from wfst_strategy.native_wfst.sequence import SequenceWriter
            from wfst_strategy.native_wfst.time_reference import terrestrial_time
        except ImportError:
            self.skipTest("requires native astronomy dependencies")
        night = date(2026, 12, 4)
        cadence = PointingCadence([3, 4], night, {(0, "r"): date(2026, 12, 3)}, {}, {0})
        grid = np.array([(1.0, 0.5)], dtype=[("ra", float), ("dec", float)])
        runtime = SimpleNamespace(active=[0], groups={0: [0]}, centers=[0], grid_dict=grid,
                                  location=EarthLocation.from_geodetic(93*u.deg, 38*u.deg))
        writer = SequenceWriter(runtime, SimpleNamespace(radec_to_id=lambda coords: 0), cadence)
        writer.wide_altitude = (-90, 90)
        with terrestrial_time():
            start = Time("2026-12-04T15:00:00")
            options = dict(id_now=0, time_end=start + 1*u.hour, sci_dither="d", exp_time=30,
                           job="sci", pre_region=[[None, None], [None, None]],
                           band_region=[[None, None], [None, None]], moon_dist=0)
            skipped, clock = writer._science_tiles([], start.copy(), filter_id="r", **options)
            self.assertEqual(skipped, [])
            self.assertEqual(clock, start)
            other_band, _ = writer._science_tiles([], start.copy(), filter_id="u", **options)
            self.assertEqual([row[8] for row in other_band], ["WF0sci"])
            extra, _ = writer.adding_extra_pointing_target([], start.copy(), "r", 0, extra_job="explicit-temp")
            self.assertEqual([row[8] for row in extra], ["explicit-temp"])
            deep, _ = writer._science_tiles([], start.copy(), filter_id="r", DW="DHugr",
                                            alt_low=-90, alt_up=90, **options)
            self.assertEqual([row[8] for row in deep], ["DHugr0sci"])
