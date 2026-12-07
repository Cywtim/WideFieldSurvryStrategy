"""Coverage projections from the final native schedule, including mixed-program periods."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from wfst_strategy.native_wfst.wf_balance import add_balance_projection


class BalanceProjectionTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        root = Path(temporary.name)
        (root / "members.csv").write_text("field_id,group\n11,90\n21,95\n22,95\n23,95\n")
        self.profile = {"_root": root, "programs": {"WF": {"grid": "wide"}},
                        "grids": {"wide": {"groups": "members.csv"}}}
        self.balance = {"bands": ["u", "g", "r"],
                        "group_coverage": {"90": {"u": 2.0, "g": 0.0, "r": 1.0},
                                           "95": {"u": 0.0, "g": 1.0, "r": 0.5}}}
        self.balance["accepted_field_nights_by_band"] = {"u": 7, "g": 9, "r": 5}
        self.balance["retained_field_ids_by_band"] = {"u": ["21", "22"], "g": ["11", "22"], "r": ["11", "21"]}
        self.plan = {"wf_balance": self.balance}

    def test_counts_only_wf_science_with_per_group_cap_and_footprint_weight(self):
        u = {"program": "WF", "object_name": "WF11sci", "band": "u"}
        g = {"program": "WF", "object_name": "WF21sci-2", "band": "g"}
        r = {"program": "WF", "object_name": "WF22sci", "band": "r"}
        periods = [{"kind": "WF", "rows": [u] * 3 + [g] * 5 + [r, dict(r, program="temp"),
                                                               dict(r, program="EX.NEP")]},
                   {"kind": "DH", "rows": [dict(r, program="DH")]},
                   {"kind": "temp", "rows": [dict(r, program="WF"), {"object_name": "EP", "band": "u"}]}]
        add_balance_projection(self.profile, self.plan, periods)
        projection = self.balance["projection"]
        self.assertEqual(projection["planned_wf_exposures"], {"u": 3, "g": 5, "r": 1})
        self.assertEqual(projection["if_all_accepted_field_nights_by_band"], {"u": 8, "g": 10, "r": 6})
        self.assertEqual(projection["all_band_completion"], {
            "bands": ["u", "g", "r"], "retained_fields": 0, "if_all_accepted_fields": 3,
            "newly_completed_fields": 3, "newly_completed_field_ids": ["11", "21", "22"]})
        self.assertEqual(projection["retained_history"], {
            "field_equivalents_by_band": {"u": 2.0, "g": 3.0, "r": 2.5},
            "global_range_field_equivalents": 1.0, "weighted_mean_within_group_range": 1.25})
        self.assertEqual(projection["if_executed"], {
            "field_equivalents_by_band": {"u": 3.0, "g": 6.0, "r": 3.5},
            "global_range_field_equivalents": 3.0, "weighted_mean_within_group_range": 2.25})

    def test_outside_pool_override_and_disabled_policy(self):
        periods = [{"kind": "WF", "rows": [{"program": "WF", "object_name": "WF21sci", "band": "i"}]}]
        self.balance["selected_bands"] = ["i"]
        add_balance_projection(self.profile, self.plan, periods)
        projection = self.balance["projection"]
        self.assertEqual(projection["planned_wf_exposures"], {"u": 0, "g": 0, "r": 0, "i": 1})
        self.assertEqual(projection["if_executed"], projection["retained_history"])
        for disabled in ({}, {"wf_balance": None}):
            add_balance_projection({}, disabled, periods)
            self.assertFalse(disabled.get("wf_balance"))

    def test_rejects_unmapped_science_field(self):
        periods = [{"kind": "WF", "rows": [{"program": "WF", "object_name": "WF31sci", "band": "u"}]}]
        with self.assertRaisesRegex(ValueError, "active group layout"):
            add_balance_projection(self.profile, self.plan, periods)

    def test_pairing_credits_same_night_distinct_science_fields_only(self):
        self.balance['same_night_pair_bands']=['u','g']
        rows=[{'program':'WF','object_name':'WF11sci','band':'u'},
              {'program':'WF','object_name':'WF11sci-1','band':'g'},
              {'program':'WF','object_name':'WF21sci','band':'u'},
              {'program':'temp','object_name':'WF21sci','band':'g'}]
        add_balance_projection(self.profile,self.plan,[{'kind':'WF','rows':rows+rows[:1]}])
        pairing=self.balance['projection']['same_night_pairing']
        self.assertEqual(pairing['shared_fields'],1)
        self.assertEqual(pairing['shared_field_ids'],['11'])
        self.assertEqual(pairing['union_fields'],2)
