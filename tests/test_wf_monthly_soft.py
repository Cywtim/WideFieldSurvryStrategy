"""Soft monthly history cannot veto otherwise feasible nightly service."""
import unittest
from datetime import date,timedelta
from wfst_strategy.native_wfst.wf_balance import monthly_constraint_mode
from wfst_strategy.native_wfst.wf_guard import candidate_summary,choose_candidate,nightly_balance_metrics
from wfst_strategy.native_wfst.wf_cadence import PointingCadence

class MonthlySoftTests(unittest.TestCase):
    def plan(self,mode='soft'):
        balance=dict(monthly_constraint_mode=mode,
                     accepted_field_nights_by_band=dict(u=1472,g=2099,r=2194),
                     previous_window=dict(accepted_field_nights_by_band=dict(u=1654,g=2166,r=2194)),
                     projection=dict(if_all_accepted_field_nights_by_band=dict(u=1632,g=2259,r=2194),
                                     planned_wf_exposures=dict(u=160,g=160,r=0),same_night_pairing=dict(shared_fields=120)),
                     recent_revisit=dict(by_band={b:dict(deadline=0) for b in 'ugr'}),
                     revisit_projection=dict(observable={b:dict(deadline_unserved=0,recent_overdue_before=10,
                                                              recent_overdue_remaining=5,due_served=5) for b in 'ugr'}))
        return dict(wf_bands=['u','g'],wf_balance=balance)

    def summary(self,mode='soft',violations=None):
        return candidate_summary(self.plan(mode),dict(visibility_violations=violations or [],unplaced=[],
                                  trial=dict(overlapping_exposures=0,short_filter_changes=0,outside_allocation=0)))

    def test_soft_monthly_excess_does_not_block_feasible_schedule(self):
        r=self.summary();self.assertTrue(r['feasible']);self.assertFalse(r['monthly_range']['passed'])
        self.assertFalse(r['monthly_range']['enforced'])
        self.assertEqual(r['monthly_range']['excess_over_reference'],87)
        self.assertFalse(self.summary('hard')['feasible'])
        self.assertFalse(self.summary(violations=['altitude'])['feasible'])

    def test_soft_mode_has_no_hard_monthly_nightly_lower_bound(self):
        m=nightly_balance_metrics(self.plan()['wf_balance'],['u','g'])
        self.assertEqual(m['monthly_necessary_range_lower_bound'],0)
        self.assertEqual(m['hypothetical_hard_monthly_lower_bound'],87)

    def test_nightly_balance_precedes_monthly_gap_at_equal_service(self):
        a=self.summary();b=self.summary()
        a['nightly_balance']['range']=20;a['monthly_range']['projected_range']=540
        b['nightly_balance']['range']=0;b['monthly_range']['projected_range']=627
        self.assertEqual(choose_candidate([a,b]),1)
        a['critical_visits_served']+=1
        self.assertEqual(choose_candidate([a,b]),0)

    def test_pairing_precedes_monthly_gap_at_equal_nightly_balance(self):
        a=self.summary();b=self.summary()
        a['same_night_pair_fields']=100;a['monthly_range']['projected_range']=540
        self.assertEqual(choose_candidate([a,b]),1)
        a['same_night_pair_fields']=120
        self.assertEqual(choose_candidate([a,b]),0)

    def test_modes_and_legacy_settings(self):
        self.assertEqual(monthly_constraint_mode({}),'soft')
        self.assertEqual(monthly_constraint_mode(dict(monthly_gap_guard=True)),'hard')
        self.assertEqual(monthly_constraint_mode(dict(monthly_gap_guard=False)),'soft')
        self.assertEqual(monthly_constraint_mode(dict(monthly_gap_guard=True,monthly_constraint_mode='soft')),'soft')
        with self.assertRaises(ValueError):monthly_constraint_mode(dict(monthly_constraint_mode='invalid'))

    def test_cooldown_remains_active_without_monthly_guard(self):
        night=date(2026,12,7)
        c=PointingCadence([4,7],night,{(1,'g'):night-timedelta(days=1)}, {},[1,2],balance={
            'bands':list('ugr'),'window_nights':30,'same_night_pair_bands':['u','g'],'selected_bands':['u','g']})
        self.assertIsNone(c.monthly_counts)
        self.assertTrue(c.monthly_visit_allowed(1,'g'))
        self.assertEqual(c.ranked_visits([(0,1),(1,2)],'g',{(1,'u'),(2,'u')}),[(1,2)])

    def test_soft_retry_only_adds_to_the_less_observed_filter(self):
        from types import SimpleNamespace
        from wfst_strategy.native_wfst.sequence import SequenceWriter
        cadence=PointingCadence([4,7],date(2026,12,7),{},{},[1,2],balance={
            'bands':list('ugr'),'window_nights':30,'same_night_pair_bands':['u','g'],'selected_bands':['u','g']})
        writer=SequenceWriter(SimpleNamespace(),None,cadence)
        self.assertTrue(writer._nightly_retry_allowed('g',{(1,'u'),(2,'u'),(1,'g')}))
        self.assertFalse(writer._nightly_retry_allowed('u',{(1,'u'),(2,'u'),(1,'g')}))
        self.assertFalse(writer._nightly_retry_allowed('g',{(1,'u'),(1,'g')}))
