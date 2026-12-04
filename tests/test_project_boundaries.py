import unittest
from datetime import datetime, timedelta, timezone
from unittest.mock import patch

from wfst_strategy.native_wfst.optional_boundaries import ProjectBoundaries


class FixedSky:
    def __init__(self, start, end):
        self.windows = [(start, end)]

    def next_start(self, early, seconds):
        for opening, closing in self.windows:
            date = max(early, opening)
            if date + timedelta(seconds=seconds) <= closing:
                return date
        return None

    def altitude(self, time):
        return 45.


class TestProjectBoundaries(unittest.TestCase):
    def setUp(self):
        self.start = datetime(2026, 12, 4, 13, tzinfo=timezone.utc)
        self.end = self.start + timedelta(seconds=121)
        self.solver = ProjectBoundaries.__new__(ProjectBoundaries)
        self.solver.start, self.solver.end = self.start, self.end
        self.solver.profile = {}
        self.solver.inst = dict(readout_seconds=1, slew_seconds=1, filter_change_seconds=10, temp_overhead_seconds=2)
        self.solver.sky = {"O": FixedSky(self.start, self.end)}
        self.solver._source = lambda target: dict(target_id="O", optional_temp_id="O", object_name="O",
                                                  ra_deg=1, dec_deg=0, seconds=5, boundary_temp=True)

    def candidate(self, last, field=None, existing=None):
        def science(offset, name, ra, kind):
            start = self.start + timedelta(seconds=offset)
            return dict(start=start, seconds=5, ra_deg=ra, dec_deg=0, band="r", program=kind, object_name=name)
        periods = [dict(id="0", kind="EX", rows=[science(0, "EX1", 105, "EX")]),
                   dict(id="1", kind="DH", rows=[science(20, "DH1", 0, "DH")]),
                   dict(id="2", kind="WF", rows=[science(last, "WF17sci-1", 1, "WF")])]
        outcome = {"status": "omitted", "reason": "proximity_gate"} if existing is None else existing
        project = [{"target_id": "O", "field_id": field, "bands": {"r": outcome}}]
        return dict(periods=periods), dict(periods=periods), {"night-plan.json": {"optional_temp": project}, "comparison.json": {}}

    @patch("wfst_strategy.native_wfst.optional_boundaries.compare", return_value={})
    def test_fills_dh_boundary_without_delaying_science(self, _):
        data = self.candidate(120)
        self.solver.end = self.start + timedelta(seconds=125)
        self.solver.sky["O"].windows[0] = (self.start + timedelta(seconds=22), self.solver.end)
        self.solver.apply(data)
        optional = data[2]["night-plan.json"]["optional_temp"][0]["bands"]["r"]
        self.assertEqual((optional["status"], optional["visits"][0]["after_period"]), ("scheduled", "1"))
        self.assertEqual(data[1]["periods"][-1]["rows"][0]["start"], self.start+timedelta(seconds=120))
        self.assertEqual(data[1]["periods"][2]["rows"][0]["optional_temp_id"], "O")

    @patch("wfst_strategy.native_wfst.optional_boundaries.compare", return_value={})
    def test_exact_wf_command_covers_without_double_counting(self, _):
        data = self.candidate(115, field=17)
        self.solver.apply(data)
        self.assertEqual(len(data[1]["periods"]), 3)
        self.assertEqual(data[2]["night-plan.json"]["optional_temp"][0]["bands"]["r"]["status"], "covered_by_science")
        self.assertEqual(data[1]["periods"][-1]["rows"][0]["program"], "WF")

    @patch("wfst_strategy.native_wfst.optional_boundaries.compare", return_value={})
    def test_native_visit_is_not_scheduled_twice(self, _):
        data = self.candidate(110, existing={"status":"scheduled", "visits":[]})
        self.solver.apply(data)
        self.assertEqual(len(data[1]["periods"]), 3)

    @patch("wfst_strategy.native_wfst.optional_boundaries.compare", return_value={})
    def test_visibility_failure_is_reported_without_reserving_any_minutes(self, _):
        data = self.candidate(115)
        self.solver.sky["O"].windows = []
        self.assertEqual(self.solver.apply(data, measure=True), {})
        self.solver.apply(data)
        outcome = data[2]["night-plan.json"]["optional_temp"][0]["bands"]["r"]
        self.assertEqual((outcome["status"], outcome["boundary_reason"]), ("omitted", "no_observable_interval"))

    @patch("wfst_strategy.native_wfst.optional_boundaries.compare", return_value={})
    def test_additional_time_reserved_only_at_a_visible_boundary(self, _):
        data = self.candidate(27)
        self.solver.end = self.start + timedelta(seconds=34)
        self.solver.sky["O"].windows = [(self.start + timedelta(seconds=21), self.solver.end)]
        solution = self.solver.apply(data, measure=True)
        self.assertEqual(solution, {2: 7})
        self.solver.apply(data)
        self.assertEqual(len(data[1]["periods"]), 3)

    def test_native_jd_roundtrip_keeps_a_visible_exact_fit(self):
        prior = dict(target_id="other", ra_deg=1, dec_deg=0, band="r", boundary_temp=True)
        right = dict(target_id="science", ra_deg=2, dec_deg=0, band="r")
        visit = dict(target_id="O", object_name="O", band="r", seconds=30, ra_deg=1, dec_deg=0, boundary_temp=True)
        self.solver.inst["temp_overhead_seconds"] = 60
        self.solver.end = self.start + timedelta(seconds=300)
        self.solver.sky["O"].windows = [(self.start, self.solver.end)]
        for delta, fits in ((-11, True), (-1000, False)):
            opening = self.start
            closing = opening + timedelta(seconds=150, microseconds=delta)
            result, reason = self.solver._fit((prior, right, opening, closing), [visit], measure=False)
            self.assertEqual(result is not None, fits)

    def group_candidate(self, science, members, bands=("r",)):
        """Build fixed science periods and project targets in the catalog's row order."""
        self.solver.end = self.start + timedelta(seconds=science[-1][0] + 5)
        periods = []
        for i, (offset, kind, band, ra) in enumerate(science):
            row = dict(start=self.start + timedelta(seconds=offset), seconds=5, ra_deg=ra, dec_deg=0,
                       band=band, program=kind, object_name=f"{kind}{i}")
            periods.append(dict(id=str(i), kind=kind, rows=[row]))
        targets = []
        positions = {}
        for name, group, ra in members:
            positions[name] = ra
            self.solver.sky[name] = FixedSky(self.start, self.solver.end)
            targets.append(dict(target_id=name, legacy_group=group, field_id=None,
                                bands={b: dict(status="omitted", reason="proximity_gate") for b in bands}))

        def source(target):
            name = target["target_id"]
            return dict(target_id=name, object_name=name, optional_temp_id=name, ra_deg=positions[name],
                        dec_deg=0, seconds=5, program="temp", boundary_temp=True)
        self.solver._source = source
        return dict(periods=periods), dict(periods=periods), {"night-plan.json": {"optional_temp": targets},
                                                               "comparison.json": {}}

    @patch("wfst_strategy.native_wfst.optional_boundaries.compare", return_value={})
    def test_partial_fit_moves_entire_group_to_later_boundary(self, _):
        data = self.group_candidate([(0, "EX", "r", 0), (16, "DH", "r", 2), (47, "WF", "r", 3)],
                                    [("A", 8, 1), ("B", 8, 2)])
        self.solver.apply(data)
        self.assertEqual([p["kind"] for p in data[1]["periods"]], ["EX", "DH", "temp", "WF"])
        block = data[1]["periods"][2]["rows"]
        self.assertEqual([r["target_id"] for r in block], ["A", "B"])
        outcomes = data[2]["night-plan.json"]["optional_temp"]
        self.assertTrue(all(t["bands"]["r"]["status"] == "scheduled" for t in outcomes))

    @patch("wfst_strategy.native_wfst.optional_boundaries.compare", return_value={})
    def test_group_can_use_separate_boundaries_for_each_band(self, _):
        data = self.group_candidate([(0, "EX", "r", 0), (28, "DH", "r", 4),
                                     (40, "WF", "u", 0), (68, "WF", "u", 4)],
                                    [("A", 8, 1), ("B", 8, 3)], bands=("u", "r"))
        self.solver.apply(data)
        self.assertEqual([(p["boundary"], [(r["target_id"], r["band"]) for r in p["rows"]])
                          for p in data[1]["periods"] if p["kind"] == "temp"],
                         [(1, [("A", "r"), ("B", "r")]), (3, [("A", "u"), ("B", "u")])])

    @patch("wfst_strategy.native_wfst.optional_boundaries.compare", return_value={})
    def test_inserting_a_nearby_singleton_cannot_split_a_scheduled_group(self, _):
        # X lies exactly on the shortest slew from A to B. An unrestricted insertion would
        # place X between them to avoid the extra slew from either end of the block.
        data = self.group_candidate([(0, "EX", "r", 0), (50, "DH", "r", 10)],
                                    [("A", 8, 0), ("B", 8, 10), ("X", None, 5)])
        self.solver.apply(data)
        block = next(p for p in data[1]["periods"] if p["kind"] == "temp")
        names = [r["target_id"] for r in block["rows"]]
        self.assertCountEqual(names, ["A", "B", "X"])
        self.assertEqual(names.index("B"), names.index("A") + 1)

    @patch("wfst_strategy.native_wfst.optional_boundaries.compare", return_value={})
    def test_invisible_member_leaves_whole_group_unplaced(self, _):
        data = self.group_candidate([(0, "EX", "r", 0), (25, "DH", "r", 4), (60, "WF", "r", 8)],
                                    [("A", 8, 2), ("B", 8, 3)])
        self.solver.sky["B"].windows = []
        self.assertEqual(self.solver.apply(data, measure=True), {})
        self.solver.apply(data)
        self.assertFalse(any(p["kind"] == "temp" for p in data[1]["periods"]))
        for target in data[2]["night-plan.json"]["optional_temp"]:
            self.assertEqual(target["bands"]["r"]["status"], "omitted")
            self.assertTrue(target["bands"]["r"]["boundary_reason"])

    @patch("wfst_strategy.native_wfst.optional_boundaries.compare", return_value={})
    def test_isolated_science_match_does_not_fulfil_part_of_a_group(self, _):
        data = self.group_candidate([(0, "DH", "r", 0), (44, "WF", "r", 1)],
                                    [("A", 8, 1), ("B", 8, 2)])
        data[2]["night-plan.json"]["optional_temp"][0]["field_id"] = 17
        data[1]["periods"][-1]["rows"][0]["object_name"] = "WF17sci-1"
        self.solver.apply(data)
        self.assertEqual([t["bands"]["r"]["status"] for t in data[2]["night-plan.json"]["optional_temp"]],
                         ["scheduled", "scheduled"])
        block = next(p for p in data[1]["periods"] if p["kind"] == "temp")
        self.assertEqual([r["target_id"] for r in block["rows"]], ["A", "B"])

    @patch("wfst_strategy.native_wfst.optional_boundaries.compare", return_value={})
    def test_later_visibility_moves_first_shutter_with_the_group(self, _):
        data = self.group_candidate([(0, "EX", "r", 0), (60, "DH", "r", 4)], [("A", 8, 1), ("B", 8, 2)])
        opens = self.start + timedelta(seconds=40)
        self.solver.sky["B"].windows = [(opens, self.solver.end)]
        self.solver.apply(data)
        block = next(p for p in data[1]["periods"] if p["kind"] == "temp")
        first, second = block["rows"]
        self.assertEqual((first["target_id"], second["target_id"], second["start"]), ("A", "B", opens))
        self.assertEqual(second["start"] - first["end"], timedelta(seconds=2))

    @patch("wfst_strategy.native_wfst.optional_boundaries.compare", return_value={})
    def test_reserve_after_dh_when_early_boundary_only_fits_part(self, _):
        # The 11-second early gap would require 5 more seconds. The later DH→WF
        # boundary needs 6 more, so a plain minimum-reservation score would pick early.
        data = self.group_candidate([(0, "EX", "r", 0), (16, "DH", "r", 2), (31, "WF", "r", 3)],
                                    [("A", 8, 1), ("B", 8, 2)])
        self.solver.end = self.start + timedelta(seconds=40)
        self.solver.apply(data)
        self.assertEqual([p["kind"] for p in data[1]["periods"]], ["EX", "DH", "WF"])
        self.assertEqual(self.solver.apply(data, measure=True), {2: 6})

    @patch("wfst_strategy.native_wfst.optional_boundaries.compare", return_value={})
    def test_early_exact_fit_uses_whole_group_without_reserving_time(self, _):
        data = self.group_candidate([(0, "EX", "r", 0), (21, "DH", "r", 2), (36, "WF", "r", 3)],
                                    [("A", 8, 1), ("B", 8, 2)])
        self.assertEqual(self.solver.apply(data, measure=True), {})
        self.solver.apply(data)
        self.assertEqual([p["kind"] for p in data[1]["periods"]], ["EX", "temp", "DH", "WF"])
        self.assertEqual([r["target_id"] for r in data[1]["periods"][1]["rows"]], ["A", "B"])
