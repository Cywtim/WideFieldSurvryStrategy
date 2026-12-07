"""Regression tests for monthly WF band selection with explicit nightly overrides."""

import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from wfst_strategy.native_wfst.night_config import build_options


class MonthlyHistoryTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.profile = {
            "_root": self.root, "timezone": "Asia/Shanghai", "native": {"recipe": "recipe.json"}, "exposures": "logs/exposures.csv",
            "grids": {"wide": {"group_version": "wf-v2", "groups": "wide.csv"},
                      "deep": {"groups": "deep.csv"}},
            "programs": {"WF": {"bands": ["u", "g", "r", "i"], "grid": "wide", "exposure_seconds": 30},
                         "DH": {"bands": ["u", "g", "r"], "grid": "deep", "exposure_seconds": 90}},
            "instrument": {"min_altitude_deg": 28}, "period_planning": {"instrument": {"filter_change_seconds": 300}},
            "complete_nights": ["2026-11-02", "2026-11-03", "2026-12-02", "2026-12-03"],
        }
        self.config = {"window_nights": 30, "bands": ["u", "g", "r"], "bands_per_night": 2}
        self.recipe = {
            "wf_balance": self.config, "wf_bands": ["r", "g"], "dh_bands": ["u", "g", "r"],
            "recurring_catalog": "ex.csv", "recurring_programs": [], "excluded_dh_groups": [],
            "options": {"extra_first_segment": True, "lookahead_gate": True, "period_hours": 2,
                        "dh_per_period": 1, "dh_alt_min": 30, "alt_lower_sci": 40, "alt_upper_sci": 77,
                        "lookahead_max_delay": 180, "group_overhead": 20, "single_band_per_night": 1},
        }
        (self.root / "recipe.json").write_text(json.dumps(self.recipe))
        (self.root / "wide.csv").write_text("field_id,group\n1,5\n2,9\n3,9\n4,9\n")
        (self.root / "deep.csv").write_text("field_id,group\n5,10\n")
        (self.root / "ex.csv").write_text("program,target_id,source_name,ra_deg,dec_deg,odd_day_ra_delta_deg,"
                                          "odd_day_dec_delta_deg,exposure_seconds,legacy_group,"
                                          "legacy_max_separation_rad,placement,mandatory,cadence\n")
        self.history = self.root / "logs/groups/wf-v2"
        self.history.mkdir(parents=True)
        self.targets = [
            {"program": "WF", "target_id": name, "field_id": field, "grid": "wide", "grid_version": "v2"}
            for name, field in [("a", "1"), ("alias", "1"), ("b", "2"), ("c", "3"), ("d", "4")]
        ]
        self.targets[-1]["active"] = False
        self.targets.append({"program": "DH", "target_id": "deep", "field_id": "5", "grid": "deep"})
        self.ledger = self.root / "logs/exposures.csv"
        self.header = "exposure_id,observed_at,program,target_id,band,seconds,quality,grid_version\n"
        self.ledger.write_text(self.header +
            "1,2026-12-02T14:00Z,WF,a,u,30,accepted,v2\n"
            "2,2026-12-02T18:00Z,WF,alias,u,30,accepted,v2\n"  # Same field after local midnight
            "3,2026-12-01T14:00Z,WF,a,u,30,accepted,v2\n"
            "4,2026-12-02T14:10Z,WF,b,r,30,accepted,v2\n"
            "5,2026-12-02T14:20Z,WF,c,g,30,rejected,v2\n"
            "6,2026-12-02T14:30Z,WF,a,g,30,pending,v2\n"
            "7,2026-11-03T14:00Z,WF,b,g,30,accepted,v2\n"  # Outgoing night
            "8,2026-12-03T14:00Z,WF,b,g,30,accepted,v2\n"  # Planning night
            "9,2026-12-02T14:40Z,DH,deep,g,90,accepted,\n"
            "10,2026-12-02T14:50Z,WF,d,g,30,accepted,v2\n")  # Inactive field
        self.matrix("u", [1, 5, 1, 0], [0, 0, 0, 0])
        self.matrix("g", [0, 0, 0, 0], [1, 0, 0, 0])
        self.matrix("r", [0, 0, 1, 8], [.25, 10, 1, 0])

    def matrix(self, band, first, second):
        with (self.history / f"sci_summary_{band}.csv").open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["group", "261202", "261203", "261103", "261102", "261202.1", "261208"])
            writer.writerow([5, *first, first[0], 1])
            writer.writerow([9, *second, second[0], 1])
            writer.writerow([10, 999, 999, 999, 999, 999, 999])  # Unrelated DH history

    def options(self, **kwargs):
        return build_options(self.profile, "2026-12-03", targets=self.targets, **kwargs)

    def test_uses_distinct_dates_in_rolling_window_and_weights_by_field_count(self):
        options = self.options()
        stats = options["wf_balance"]
        self.assertEqual((stats["window_start"], stats["window_end"]), ("2026-11-04", "2026-12-03"))
        self.assertEqual(stats["history_through"], "2026-12-02")
        self.assertEqual(stats["history_nights"], 29)
        self.assertEqual(stats["nights_in_summary"], {"u": 1, "g": 1, "r": 1})
        self.assertEqual(stats["missing_summary_nights"], {"u": 28, "g": 28, "r": 28})
        self.assertEqual(stats["confirmed_complete_nights"], 1)
        self.assertEqual(stats["group_coverage"], {5: {"u": 1, "g": 0, "r": 0}, 9: {"u": 0, "g": 1, "r": .25}})
        self.assertEqual(stats["band_mean_coverage"], {"u": .25, "g": .75, "r": .1875})
        previous = stats["previous_window"]
        self.assertEqual((previous["window_start"], previous["window_end"]), ("2026-11-03", "2026-12-02"))
        self.assertEqual(previous["history_nights"], 30)
        self.assertEqual(previous["nights_in_summary"], {"u": 2, "g": 2, "r": 2})
        self.assertEqual(previous["missing_summary_nights"], {"u": 28, "g": 28, "r": 28})
        self.assertEqual(previous["confirmed_complete_nights"], 2)
        self.assertEqual(previous["band_mean_coverage"], {"u": .5, "g": .75, "r": 1.1875})
        # Group means favor r/u. Accepted visits choose g/r, ignoring QC failures and extra rows.
        self.assertEqual(stats["selection_metric"], "accepted_field_nights_by_band")
        self.assertEqual(stats["accepted_field_nights_by_band"], {"u": 2, "g": 0, "r": 1})
        self.assertEqual(previous["accepted_field_nights_by_band"], {"u": 2, "g": 1, "r": 1})
        self.assertEqual(stats["retained_field_ids_by_band"], {"u": ["1"], "g": [], "r": ["2"]})
        self.assertEqual(stats["selected_bands"], ["g", "r"])
        self.assertEqual(stats["selection_source"], "monthly_history")
        self.assertEqual(options["band_order"], {0: "g", 1: "r"})
        self.assertEqual(options["dh_filters"], ["u", "g", "r"])

    def test_explicit_bands_and_disabling_policy(self):
        options = self.options(wf_bands=["i"], overrides={"wf_bands": ["g"]})
        self.assertEqual(options["band_order"], {0: "i"})
        self.assertEqual(options["wf_balance"]["selection_source"], "explicit_wf_bands")
        options = self.options(overrides={"wf_bands": ["r", "g", "u"]})
        self.assertEqual(options["band_order"], {0: "r", 1: "g", 2: "u"})
        self.assertEqual(options["wf_balance"]["selection_source"], "nightly_recipe")
        # Disabling the policy restores recipe filters and skips its history reads.
        (self.history / "sci_summary_u.csv").unlink()
        options = self.options(overrides={"wf_balance": None})
        self.assertNotIn("wf_balance", options)
        self.assertEqual(options["band_order"], {0: "r", 1: "g"})

    def test_empty_window_has_explicit_tie_break_and_shows_missing_dates(self):
        self.ledger.write_text(self.header)
        for band in self.config["bands"]:
            (self.history / f"sci_summary_{band}.csv").write_text("group,261203\n5,1\n9,1\n")
        stats = self.options()["wf_balance"]
        self.assertEqual(stats["nights_in_summary"], dict.fromkeys(self.config["bands"], 0))
        self.assertEqual(stats["selected_bands"], ["u", "g"])

    def test_one_night_window_starts_with_zero_carry_in(self):
        config = {**self.config, "window_nights": 1, "bands": ["g", "u", "r"]}
        stats = self.options(overrides={"wf_balance": config})["wf_balance"]
        self.assertEqual(stats["window_start"], stats["window_end"])
        self.assertEqual(stats["history_nights"], 0)
        self.assertEqual(stats["missing_summary_nights"], dict.fromkeys(config["bands"], 0))
        self.assertEqual(stats["band_mean_coverage"], dict.fromkeys(config["bands"], 0))
        self.assertEqual(stats["selected_bands"], ["g", "u"])
        self.assertEqual(stats["previous_window"]["band_mean_coverage"], {"u": .25, "g": .75, "r": .1875})

    def test_saturates_each_group_per_band_per_night_before_weighting(self):
        self.matrix("u", [4, 0, 7, 0], [.5, 0, .25, 0])
        stats = self.options()["wf_balance"]
        self.assertEqual(stats["group_coverage"][5]["u"], 1.0)
        self.assertEqual(stats["group_coverage"][9]["u"], .5)
        self.assertEqual(stats["band_mean_coverage"]["u"], .625)
        self.assertEqual(stats["previous_window"]["band_mean_coverage"]["u"], 1.0625)

    def test_inconsistent_duplicate_and_invalid_policy_rejected(self):
        for bad in ({"window_nights": 0}, {"bands": ["u", "u"]}, {"bands_per_night": True},
                    {"bands": ["z"]}, {"bands_per_night": 4}):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.options(overrides={"wf_balance": {**self.config, **bad}})
        (self.history / "sci_summary_u.csv").write_text("group,261202,261202.1\n5,.25,.75\n9,0,0\n")
        with self.assertRaisesRegex(ValueError, "Conflicting duplicate date"):
            self.options()

    def test_cadence_filters_candidates_and_preserves_explicit_bands(self):
        self.profile['programs']['WF']['cadence_nights'] = [4, 7]
        self.ledger.write_text(self.header +
            '1,2026-11-26T14:00Z,WF,b,r,30,accepted,v2\n'
            '2,2026-12-02T14:00Z,WF,a,g,30,accepted,v2\n'
            '3,2026-12-02T14:00Z,WF,b,r,30,rejected,v2\n')
        options = self.options(eligible_fields={'2'})
        recent = options['wf_balance']['recent_revisit']
        self.assertEqual(recent['eligible_field_ids'], ['2'])
        self.assertEqual(recent['by_band']['r']['deadline'], 1)
        self.assertEqual(options['wf_balance']['selected_bands'][0], 'r')
        forced = self.options(wf_bands=['u','g'], eligible_fields={'2'})
        self.assertEqual(forced['wf_balance']['selected_bands'], ['u','g'])
        for bad in [-.1, 1.1, True, '0.5']:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.options(overrides={'wf_balance':{**self.config, 'recent_weight':bad}})

    def test_final_projection_uses_observing_night_from_plan(self):
        from unittest.mock import patch
        from wfst_strategy.native_wfst.wf_balance import add_balance_projection
        self.profile['programs']['WF']['cadence_nights']=[4,7]
        self.profile['_profile_path']='test-profile.json'
        balance=self.options(eligible_fields={'1','2','3'})['wf_balance']
        plan={'night':'2026-12-03','wf_balance':balance}
        with patch('wfst_strategy.native_wfst.wf_balance.config.load', return_value=(self.profile,self.targets)):
            add_balance_projection(self.profile,plan,[])
        self.assertEqual(balance['revisit_projection']['cadence_nights'],[4,7])
        self.assertEqual(balance['revisit_projection']['observable']['r']['known_fields'],1)

    def test_same_night_pair_configuration(self):
        for pair in [['u'],['u','u'],['u','g','r'],['u','i'],'ug']:
            with self.subTest(pair=pair),self.assertRaises(ValueError):
                self.options(overrides={'wf_balance':{**self.config,'same_night_pair_bands':pair}})
        stats=self.options(overrides={'wf_balance':{**self.config,'same_night_pair_bands':['u','g']}})['wf_balance']
        self.assertEqual(stats['same_night_pair_bands'],['u','g'])
