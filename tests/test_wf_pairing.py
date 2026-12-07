"""Same-night colors cannot bypass cadence or monthly limits."""
from datetime import date, timedelta
import unittest
from wfst_strategy.native_wfst.wf_cadence import PointingCadence
from wfst_strategy.native_wfst.wf_guard import choose_candidate

class PairingTests(unittest.TestCase):
    night=date(2026,12,6)
    def cadence(self, ages, selected=('u','g')):
        accepted={(f,b):self.night-timedelta(days=a) for f,b,a in ages}
        balance={'bands':['u','g','r'],'window_nights':30,'same_night_pair_bands':['u','g'],'selected_bands':selected}
        return PointingCadence([4,7],self.night,accepted,{},[1,2,3],balance=balance)

    def test_first_pass_seeds_urgent_eligible_partner(self):
        c=self.cadence([(1,'u',30),(2,'u',30),(3,'u',30),(1,'g',7),(2,'g',4),(3,'g',1)])
        self.assertEqual(c.ranked_visits([(0,3),(1,2),(2,1)],'u'),[(2,1),(1,2),(0,3)])
        self.assertEqual(c.pair_priority(3,'u'),0)

    def test_second_pass_closes_pairs_within_same_cadence_priority(self):
        c=self.cadence([(1,'g',4),(2,'g',4),(3,'g',7)])
        self.assertEqual(c.ranked_visits([(0,1),(1,2),(2,3)],'g',{(2,'u')}),[(2,3),(1,2),(0,1)])
        c.committed.add((2,'u'))
        self.assertEqual(c.pair_priority(2,'g'),20)

    def test_partner_does_not_override_cooldown_or_monthly_guard(self):
        c=self.cadence([(1,'g',1)])
        self.assertEqual(c.ranked_visits([(0,1)],'g',{(1,'u')}),[])
        c.enable_monthly_guard({'accepted_field_nights_by_band':{'u':10,'g':30,'r':20},
                               'previous_window':{'accepted_field_nights_by_band':{'u':10,'g':30,'r':20}}})
        self.assertFalse(c.monthly_visit_allowed(2,'g'))
        self.assertTrue(c.monthly_visit_allowed(2,'g',{(2,'u')}))

    def test_pairing_inactive_for_a_different_filter_set(self):
        c=self.cadence([],selected=('g','r'))
        self.assertEqual(c.pair_bands,())
        self.assertEqual(len(c.visit_priority(1,'g')),3)

    def test_candidate_pairing_breaks_revisit_ties(self):
        def row(critical,pairs,due):
            return dict(feasible=True,critical_visits_served=critical,same_night_pair_fields=pairs,
                        due_visits_served=due,monthly_range={'projected_range':20})
        self.assertEqual(choose_candidate([row(10,1,100),row(10,20,20)]),1)
        self.assertEqual(choose_candidate([row(11,1,100),row(10,20,20)]),0)
