"""A good cadence score cannot excuse a growing monthly coverage gap."""
from datetime import date
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from wfst_strategy.native_wfst.wf_guard import monthly_range_check, choose_candidate, guarded_generate


class GuardTests(unittest.TestCase):
    def balance(self, projected, retained=None):
        return {'accepted_field_nights_by_band':retained or {'u':10,'g':20,'r':30},
                'previous_window':{'accepted_field_nights_by_band':{'u':10,'g':20,'r':30}},
                'projection':{'if_all_accepted_field_nights_by_band':projected}}

    def test_uses_stricter_previous_and_retained_range(self):
        check=monthly_range_check(self.balance({'u':15,'g':30,'r':40},{'u':0,'g':20,'r':30}))
        self.assertEqual(check['maximum_allowed_range'],20)
        self.assertEqual(check['projected_range'],25)
        self.assertFalse(check['passed'])
        self.assertTrue(monthly_range_check(self.balance({'u':20,'g':20,'r':40}))['passed'])

    def test_cadence_cannot_override_guard(self):
        def row(passed, critical, gap):
            return dict(feasible=passed, valid_schedule=True, critical_visits_served=critical,
                        due_visits_served=critical, monthly_range={'projected_range':gap})
        rows=[row(False,100,100),row(True,2,10),row(True,4,15)]
        self.assertEqual(choose_candidate(rows),2)
        self.assertEqual(choose_candidate([row(False,100,25),row(False,2,20)]),1)
        with self.assertRaises(ValueError):choose_candidate([{'valid_schedule':False}])

    def test_full_candidate_selection_preserves_outputs_and_fixed_choices(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            (root/'recipe.json').write_text(json.dumps({'wf_balance':{'bands':['u','g','r'],'bands_per_night':2,'window_nights':30,'monthly_constraint_mode':'hard'}}))
            profile={'_root':root,'native':{'recipe':'recipe.json'},'programs':{'WF':{'cadence_nights':[4,7]}}}
            args=SimpleNamespace(recipe=None,spec=None,wf_bands=None,output_dir=root/'trial',night=date(2026,12,6),start=None,end=None)
            calls=[]
            def generate(candidate,profile,targets):
                bands=candidate.wf_bands; calls.append(bands)
                output=candidate.output_dir;output.mkdir()
                totals={b:10*(i+1)+10*(b in bands) for i,b in enumerate(['u','g','r'])}
                balance=self.balance(totals)
                balance['projection']['planned_wf_exposures']={b:10 for b in bands}
                balance['recent_revisit']={'by_band':{b:{'deadline':i+1} for i,b in enumerate(['u','g','r'])}}
                balance['revisit_projection']={'observable':{b:dict(deadline_unserved=0 if b in bands else i+1,
                    recent_overdue_before=2,recent_overdue_remaining=0 if b in bands else 2,due_served=10 if b in bands else 0)
                    for i,b in enumerate(['u','g','r'])}}
                (output/'night-plan.json').write_text(json.dumps({'wf_bands':bands,'wf_balance':balance}))
                (output/'comparison.json').write_text(json.dumps({'trial':{'overlapping_exposures':0,'short_filter_changes':0,'outside_allocation':[]}}))
                (output/'schedule.csv').write_text(','.join(bands))
                return output
            with patch('wfst_strategy.native_wfst.night_config.build_options'), patch('wfst_strategy.planner.allocation_window',return_value=(args.night,None,None)):
                out=guarded_generate(args,profile,[],generate)
                self.assertEqual(calls,[['u','g'],['u','r'],['g','r']])
                self.assertEqual((out/'schedule.csv').read_text(),'u,r')
                review=json.loads((out/'balance-guard.json').read_text())
                self.assertTrue(review['passed'])
                self.assertEqual(review['chosen_bands'],['u','r'])
                self.assertFalse((root/'obs').exists())
                args.output_dir=root/'obs/261206'
                with self.assertRaisesRegex(ValueError,'outside the official'):guarded_generate(args,profile,[],generate)
                args.output_dir=root/'fixed';args.wf_bands=['g','r']
                guarded_generate(args,profile,[],generate)
                self.assertEqual(len(calls),4)
                fixed_review=json.loads((args.output_dir/'balance-guard.json').read_text())
                self.assertEqual(fixed_review['chosen_bands'],['g','r'])
                self.assertTrue(fixed_review['operator_fixed_bands'])
                self.assertFalse(fixed_review['passed'])
                self.assertEqual(json.loads((args.output_dir/'comparison.json').read_text())['status'],'partial')
                args.output_dir=None
                with self.assertRaisesRegex(ValueError,'No schedule satisfies'):
                    guarded_generate(args,profile,[],generate)
                self.assertFalse((root/'obs/261206').exists())

    def test_budget_releases_capacity_only_after_deficient_filter_is_credited(self):
        from wfst_strategy.native_wfst.wf_cadence import PointingCadence
        cadence=PointingCadence([4,7],date(2026,12,6),{},{},[1,2,3])
        balance=self.balance({'u':10,'g':20,'r':30})
        cadence.enable_monthly_guard(balance)
        self.assertFalse(cadence.monthly_visit_allowed(1,'r'))
        self.assertTrue(cadence.monthly_visit_allowed(1,'u'))
        self.assertTrue(cadence.monthly_visit_allowed(1,'r',{(1,'u')}))
        self.assertFalse(cadence.monthly_visit_allowed(2,'r',{(1,'u'),(1,'r')}))
        cadence.committed.add((1,'u'))
        self.assertFalse(cadence.monthly_visit_allowed(2,'r',{(1,'u'),(1,'r')}))
        self.assertTrue(cadence.monthly_visit_allowed(2,'r',{(2,'u'),(1,'r')}))

    def test_expiry_deficit_can_be_repaired_incrementally(self):
        from wfst_strategy.native_wfst.wf_cadence import PointingCadence
        cadence=PointingCadence([4,7],date(2026,12,6),{},{},[1,2,3])
        balance=self.balance({'u':0,'g':20,'r':30},{'u':0,'g':20,'r':30})
        cadence.enable_monthly_guard(balance)
        self.assertEqual(cadence.monthly_range_cap,20)
        self.assertTrue(cadence.monthly_visit_allowed(1,'u'))
        self.assertFalse(cadence.monthly_visit_allowed(1,'r'))
        self.assertTrue(cadence.monthly_visit_allowed(1,'g'))
