"""Separate recorded sky gaps from provisional one-band scheduling opportunities."""

from datetime import date, timedelta
import unittest

from wfst_strategy.native_wfst.single_pass import deferred_pass_fits, rank_passes
from wfst_strategy.native_wfst.wf_balance import ordinary_wf_visits
from wfst_strategy.native_wfst.wf_cadence import PointingCadence


class SinglePassTests(unittest.TestCase):
    night = date(2026, 12, 10)

    def cadence(self, ages):
        accepted = {key: self.night - timedelta(days=age) for key, age in ages.items()}
        return PointingCadence((4, 7), self.night, accepted, {}, {1, 2, 3, 4})

    def test_all_survey_bands_count_and_seven_nights_is_still_due(self):
        cadence = self.cadence({(1, "u"): 3, (1, "g"): 20, (2, "r"): 7, (3, "u"): 8})
        cadence.rejected[3, "g"] = self.night - timedelta(days=1)
        result = rank_passes(cadence, "ugr", {"g": [1, 2, 3, 3, 4]})
        self.assertEqual(result["measured_overdue_field_ids"], [3])
        self.assertEqual(result["unknown_history_field_ids"], [4])
        self.assertEqual(result["alternatives"]["g"], [
            dict(field_id=3, gap_nights=8, last_accepted="2026-12-02", last_accepted_in_band=None)])

    def test_any_scheduled_filter_suppresses_duplicate_only_for_this_review(self):
        cadence = self.cadence({(1, "g"): 11, (2, "g"): 12, (3, "g"): 13})
        cadence.committed.add((2, "r"))
        result = rank_passes(cadence, "ugr", {"g": [1, 2, 3]}, planned_fields=["1"])
        self.assertEqual(result["already_planned_overdue_field_ids"], [1, 2])
        self.assertEqual(result["measured_overdue_field_ids"], [1, 2, 3])
        self.assertEqual([r["field_id"] for r in result["alternatives"]["g"]], [3])
        self.assertEqual(cadence.committed, {(2, "r")})
        self.assertEqual(len(cadence.accepted), 3)

    def test_one_filter_for_whole_pass_and_longest_gap_with_limited_capacity(self):
        cadence = self.cadence({(1, "g"): 30, (2, "u"): 18, (3, "r"): 11})
        fields = {"g": [2, 3], "r": [1, 3]}
        result = rank_passes(cadence, "ugr", fields, max_fields=1)
        self.assertEqual(result["preferred_band"], "r")
        self.assertEqual([r["field_id"] for r in result["alternatives"]["r"]], [1])
        self.assertEqual(rank_passes(cadence, "ugr", fields, max_fields=0)["preferred_band"], None)

    def test_less_recent_band_breaks_equal_sky_gap_and_input_order_breaks_ties(self):
        cadence = self.cadence({(1, "u"): 8, (1, "r"): 9, (1, "g"): 14})
        self.assertEqual(rank_passes(cadence, "ugr", {"r": [1], "g": [1]})["preferred_band"], "g")
        del cadence.accepted[1, "r"], cadence.accepted[1, "g"]
        self.assertEqual(rank_passes(cadence, "ugr", {"r": [1], "g": [1]})["preferred_band"], "r")

    def test_reference_schedule_excludes_temp_and_collapses_dither_to_field(self):
        temp = dict(program="temp", object_name="WF2sci-1", band="r")
        science = dict(program="WF", object_name="WF1sci-2", band="g")
        periods = [dict(kind="WF", rows=[temp, science]), dict(kind="temp", rows=[science])]
        self.assertEqual(list(ordinary_wf_visits(periods)), [("1", "g")])

    def test_native_window_admission_keeps_exact_time_boundaries(self):
        window = dict(now_ok=False, usable_min=40, delay_min=180)
        self.assertTrue(deferred_pass_fits(window, 40, 180))
        self.assertFalse(deferred_pass_fits(window, 41, 180))
        self.assertFalse(deferred_pass_fits(window, 40, 179))
        self.assertFalse(deferred_pass_fits(window, 0, 180))
        self.assertFalse(deferred_pass_fits(dict(window, now_ok=True), 40, 180))
