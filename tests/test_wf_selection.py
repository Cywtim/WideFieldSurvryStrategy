"""Revisit-aware filter choices must not be hidden by monthly oversupply."""
from datetime import date, timedelta
import unittest
from wfst_strategy.native_wfst.wf_selection import recent_demand
from wfst_strategy.native_wfst.wf_cadence import PointingCadence


class RevisitSelectionTests(unittest.TestCase):
    night = date(2026, 12, 6)

    def select(self, ages, monthly=None, fields=('1',)):
        visits = [(field, band, self.night-timedelta(days=age)) for field, band, age in ages]
        return recent_demand(visits, fields, ['u','g','r'], self.night, [4,7],
                             monthly or {'u':10,'g':20,'r':30})

    def test_deadline_r_survives_monthly_excess(self):
        result = self.select([('1','u',1),('1','g',2),('1','r',7)])
        self.assertEqual(result['ranked_bands'][0], 'r')
        self.assertEqual(result['by_band']['r']['deadline'],1)
        self.assertEqual(result['by_band']['r']['monthly_deficit'],0)

    def test_monthly_deficit_breaks_equal_recent_pressure(self):
        result = self.select([('1',b,5) for b in ['u','g','r']])
        self.assertEqual(result['ranked_bands'],['u','g','r'])

    def test_invisible_and_future_visits_do_not_change_selection(self):
        result = self.select([('2','r',7),('1','g',-1)])
        self.assertFalse(result['by_band']['r']['critical'])
        self.assertEqual(result['by_band']['g']['known_fields'],0)
        self.assertEqual(result['ranked_bands'][:2],['u','g'])

    def test_old_overdue_separate_from_recent_and_unknown(self):
        result = self.select([('1','r',8),('2','r',60)],fields=('1','2','3'))
        stats = result['by_band']['r']
        self.assertEqual((stats['overdue'],stats['recent_overdue'],stats['unknown_fields']),(2,1,1))
        self.assertIsNone(stats['mean_observed_gap_nights'])

    def test_average_gaps_deduplicate_nights(self):
        result = self.select([('1','r',4),('1','r',4),('1','r',11),('1','r',18)])
        self.assertEqual(result['by_band']['r']['mean_observed_gap_nights'],7)
        self.assertEqual(result['by_band']['r']['observed_gap_count'],2)

    def test_four_to_seven_night_boundary(self):
        for age, expected in [(3,'cooldown'),(4,'due'),(6,'due'),(7,'due'),(8,'overdue')]:
            with self.subTest(age=age):
                cadence=PointingCadence([4,7],self.night,{(1,'r'):self.night-timedelta(days=age)},{},[1])
                self.assertEqual(cadence.status(1,'r')[0],expected)

    def test_ancient_debt_does_not_inflate_recent_pressure(self):
        result = self.select([('1','u',100)])
        self.assertEqual(result['by_band']['u']['recent_pressure'],0)
        self.assertEqual(result['by_band']['u']['older_overdue'],1)

    def test_projection_counts_same_band_only_and_keeps_unknown_separate(self):
        from wfst_strategy.native_wfst.wf_selection import project_revisit
        visits=[('1','r',self.night-timedelta(days=8)),('2','r',self.night-timedelta(days=7))]
        report=project_revisit(visits, ['1','2','3'], ['u','r'], self.night, [4,7], {'u':{'1'},'r':{'2'}})
        self.assertEqual(report['r']['overdue_remaining'],1)
        self.assertEqual(report['r']['deadline_unserved'],0)
        self.assertEqual(report['r']['next_night_overdue'],1)
        self.assertEqual(report['r']['unknown_fields'],1)
