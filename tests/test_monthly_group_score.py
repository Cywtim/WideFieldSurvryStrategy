"""Monthly filter coverage influences feasible WF groups and single-pass opportunities."""
from datetime import date
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock

try:
    from wfst_strategy.native_wfst.scheduler import AutoSurvey, _monthly_group_priorities
except ImportError:
    AutoSurvey = None


@unittest.skipUnless(AutoSurvey, "native scheduling requires astronomy dependencies")
class MonthlyGroupScoreTest(unittest.TestCase):
    def test_uses_tonights_filters_local_imbalance_and_absolute_coverage(self):
        balance = {"bands": ["u", "g", "r"], "group_coverage": {
            "12": {"u": 1, "g": 1, "r": 1},
            "98": {"u": 1, "g": 1, "r": 8},
            "75": {"u": 0, "g": 0, "r": 0},
            "76": {"u": 8, "g": 8, "r": 8},
        }}
        scores = _monthly_group_priorities(balance, ("u", "g"))
        self.assertGreater(scores[98], scores[12])
        self.assertGreater(scores[75], scores[12])
        self.assertGreater(scores[12], scores[76])
        self.assertGreater(scores[76], 0)
        r_scores = _monthly_group_priorities(balance, ("r",))
        self.assertLess(r_scores[98], r_scores[12])
        self.assertEqual(scores, _monthly_group_priorities(balance, ("z", "u", "g")))
        self.assertIsNone(_monthly_group_priorities(balance, ("z",)))
        self.assertIsNone(_monthly_group_priorities(None, ("u",)))

    def test_pair_that_closes_a_local_gap_takes_priority(self):
        balance = {"bands": ["u", "g", "r"], "group_coverage": {
            0: {"u": 0, "g": 0, "r": 0},
            1: {"u": 6, "g": 7, "r": 6},
        }}
        scores = _monthly_group_priorities(balance, ("u", "r"))
        self.assertGreater(scores[1], scores[0])

    def test_four_night_factor_and_hard_visibility_gates(self):
        with TemporaryDirectory() as directory:
            for band in ("u", "g"):
                Path(directory, f"sci_summary_{band}.csv").write_text(
                    "group,261202,261201,261130,261129\n0,1,0,0,0\n1,0,0,0,0\n"
                )
            survey = AutoSurvey.__new__(AutoSurvey)
            survey.band_order = {0: "u", 1: "g"}
            survey.log_folder = directory
            survey.observing_date = date(2026, 12, 3)
            survey._group_history = {}
            survey.wf_monthly_priority = None
            self.assertEqual(survey.group_repeatability(0)[0], 0.02)
            self.assertEqual(survey.group_repeatability(1)[0], 1.0)

            survey.wf_monthly_priority = {0: 1.4, 1: 0.5}
            self.assertAlmostEqual(survey.group_repeatability(0)[0], 1.4 * (0.8 + 0.2 * 0.02))
            self.assertEqual(survey.group_repeatability(1)[0], 0.5)
            survey.group_alt_ability = Mock(return_value=(1, 55, 0.02))
            survey.group_moon_ability = Mock(return_value=(1, 90))
            survey.group_ra_ability = Mock(return_value=(1, 0, True))
            survey._group_schedulable = Mock(return_value=1)
            survey.visited = [1, 1]
            self.assertGreater(survey._group_score(0, None)[0], survey._group_score(1, None)[0])
            survey.group_moon_ability.return_value = (0, 1)
            self.assertEqual(survey._group_score(0, None)[0], 0)
            survey.group_moon_ability.return_value = (1, 90)
            survey._group_schedulable.return_value = 0
            self.assertEqual(survey._group_score(0, None)[0], 0)

    def test_single_pass_quota_uses_monthly_score_then_rotation(self):
        survey = AutoSurvey.__new__(AutoSurvey)
        survey.runtime = SimpleNamespace(wf_count=2)
        survey.visited = [1, 1]
        survey.set_2layer = {0: [100], 1: [101]}
        survey.group_alt_ability = Mock(return_value=(0.1, 80, -0.1))
        survey.group_moon_ability = Mock(return_value=(1, 90))
        survey._group_window_profile = Mock(return_value={
            "now_ok": False, "usable_min": 60, "delay_min": 5, "from_jd": 1.5,
        })
        survey.group_repeatability = lambda group: ((0.2, 0.9)[group], None)
        survey._sb_last_pick_days = lambda group: (20, 2)[group]
        survey._days_since_cover = lambda group: 10
        survey.single_band_per_night = 1
        survey.wf_monthly_priority = None
        self.assertEqual(survey._lookahead_candidates_impl(None, None)[0][0], 0)
        survey.wf_monthly_priority = {0: 0.2, 1: 0.9}
        self.assertEqual(survey._lookahead_candidates_impl(None, None)[0][0], 1)
        survey.group_repeatability = lambda group: (1, None)
        self.assertEqual(survey._lookahead_candidates_impl(None, None)[0][0], 0)
