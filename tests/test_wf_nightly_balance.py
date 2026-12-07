"""Nightly filter balance respects service and monthly constraints."""
import unittest
from wfst_strategy.native_wfst.wf_guard import nightly_balance_metrics, choose_candidate

class NightlyBalanceTests(unittest.TestCase):
    def balance(self,u=212,g=124):
        return dict(accepted_field_nights_by_band=dict(u=1472,g=2099,r=2194),
                    previous_window=dict(accepted_field_nights_by_band=dict(u=1654,g=2166,r=2194)),
                    projection=dict(if_all_accepted_field_nights_by_band=dict(u=1472+u,g=2099+g,r=2194)))

    def candidate(self,gap,critical=44,pairs=64,due=27,enabled=True,feasible=True):
        return dict(feasible=feasible,valid_schedule=True,critical_visits_served=critical,
                    same_night_pair_fields=pairs,due_visits_served=due,
                    nightly_balance=dict(range=gap,enabled=enabled),
                    monthly_range=dict(projected_range=540-gap),planned_wf_exposures=dict(u=210,g=124))

    def test_selected_filters_and_monthly_lower_bound(self):
        result=nightly_balance_metrics(self.balance(),['u','g'])
        self.assertEqual(result['visits_by_band'],dict(u=212,g=124))
        self.assertEqual(result['range'],88)
        self.assertEqual(result['monthly_necessary_range_lower_bound'],87)
        self.assertEqual(result['excess_over_monthly_lower_bound'],1)
        self.assertEqual(nightly_balance_metrics(self.balance(211,124),['u','g'])['range'],87)

    def test_zero_visit_selected_filter_is_counted(self):
        self.assertEqual(nightly_balance_metrics(self.balance(212,0),['u','g'])['range'],212)
        self.assertEqual(nightly_balance_metrics(self.balance(),['u'])['range'],0)

    def test_smaller_nightly_range_precedes_monthly_improvement(self):
        self.assertEqual(choose_candidate([self.candidate(88),self.candidate(87)]),1)

    def test_balance_cannot_override_monthly_feasibility_or_service_or_pairs(self):
        self.assertEqual(choose_candidate([self.candidate(88),self.candidate(0,feasible=False)]),0)
        self.assertEqual(choose_candidate([self.candidate(88),self.candidate(0,critical=43)]),0)
        self.assertEqual(choose_candidate([self.candidate(88),self.candidate(0,due=26)]),0)
        self.assertEqual(choose_candidate([self.candidate(88),self.candidate(0,pairs=63)]),0)

    def test_disabled_nightly_preference_retains_monthly_tiebreak(self):
        self.assertEqual(choose_candidate([self.candidate(88,enabled=False),self.candidate(87,enabled=False)]),0)
