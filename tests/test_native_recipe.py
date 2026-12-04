"""WFST nightly recipe, linked targets and independent filter selections."""
import csv
import json
import math
import tempfile
import unittest
from pathlib import Path

from wfst_strategy.native_wfst.night_config import build_options, altitude_limits


class NativeRecipeTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        root = Path(directory.name)
        self.profile = {
            "_root": root,
            "native": {"recipe": "recipe.json"},
            "grids": {"deep": {"groups": "deep.csv"}},
            "instrument": {"min_altitude_deg": 28, "max_altitude_deg": 85},
            "period_planning": {"instrument": {"filter_change_seconds": 280, "max_altitude_deg": 80}},
            "programs": {
                "WF": {"bands": ["u", "g", "r"], "exposure_seconds": 45},
                "DH": {"bands": ["u", "g", "r"], "exposure_seconds": 90, "grid": "deep"},
                "EX.test": {"kind": "recurring", "bands": ["u", "g", "r"]},
                "temp": {"kind": "temp", "bands": ["r"]},
            },
        }
        recipe = {
            "wf_bands": ["r", "g"], "dh_bands": ["u", "g", "r"],
            "recurring_programs": ["EX.test"], "recurring_catalog": "recurring.csv",
            "excluded_dh_groups": [96],
            "options": {
                "extra_first_segment": True, "period_hours": 2, "dh_per_period": 1,
                "dh_alt_min": 30, "alt_lower_sci": 40, "alt_upper_sci": 77,
                "lookahead_gate": True, "lookahead_max_delay": 180,
                "single_band_per_night": 1, "group_overhead": 20,
            },
        }
        (root / "recipe.json").write_text(json.dumps(recipe), encoding="utf-8")
        (root / "deep.csv").write_text("field_id,group\nA,96\nB,97\nC,97\n", encoding="utf-8")
        columns = ("program", "target_id", "ra_deg", "dec_deg", "source_name", "odd_day_ra_delta_deg",
                   "odd_day_dec_delta_deg", "exposure_seconds", "legacy_group", "legacy_max_separation_rad",
                   "placement", "mandatory", "cadence")
        with (root / "recurring.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(columns)
            writer.writerows([
                ("EX.test", "a", 359.5, 25, "repeat", 1, -0.25, 30, 7, "", "before", "true", ""),
                ("EX.test", "b", 30, 10, "repeat", 0, 0, 60, 7, 2.0, "after", "false", 45),
                ("temp", "t", 30, 10, "transient", 0, 0, 90, 9, "", "before", "false", ""),
            ])

    def test_recurring_geometry_and_cadence(self):
        even = build_options(self.profile, "2026-12-02")
        odd = build_options(self.profile, "2026-12-03")
        self.assertEqual(odd["extra_name"], ["repeat", "repeat"])
        self.assertEqual(odd["extra_group"], [7, 7])
        self.assertEqual(odd["extra_exp"], [30, 60])
        self.assertEqual(odd["extra_when"], ["before", "after"])
        self.assertEqual(odd["extra_must"], [True, False])
        self.assertEqual(odd["extra_cadence"], [None, 45])
        self.assertEqual(odd["extra_dist"], [None, 2.0])
        self.assertEqual(odd["ex_alt_limits"], (28, 80))
        self.assertAlmostEqual(math.degrees(odd["extra_id"][0][0]), 0.5)
        self.assertAlmostEqual(math.degrees(odd["extra_id"][0][1]), 24.75)
        self.assertAlmostEqual(math.degrees(even["extra_id"][0][0]), 359.5)
        self.assertEqual(odd["extra_id"][1], even["extra_id"][1])

    def test_enabled_project_optional_candidates_are_additive_and_date_scoped(self):
        root = self.profile["_root"]
        recipe = json.loads((root / "recipe.json").read_text())
        recipe["optional_temp_catalog"] = "optional.csv"
        (root / "recipe.json").write_text(json.dumps(recipe))
        columns = ("source_name", "field_id", "ra_deg", "dec_deg", "window_start", "window_end",
                   "enabled", "exposure_seconds", "legacy_group", "legacy_max_separation_rad",
                   "placement", "mandatory", "cadence")
        with (root / "optional.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(columns)
            common = (30, 8, 0.2, "after", "false", "")
            writer.writerows([
                ("field", 2250, "", "", "2026-12-03", "2026-12-03", "true", *common),
                ("coords", "", 30, -12, "", "", "true", *common),
                ("retired", "", 0, 0, "", "", "false", *common),
                ("expired", "", 0, 0, "", "2026-12-02", "true", *common),
                ("future", "", 0, 0, "2026-12-04", "", "true", *common),
            ])

        dec3 = build_options(self.profile, "2026-12-03", explicit_temp_ids=["EP"])
        self.assertEqual(dec3["extra_name"], ["repeat", "repeat", "field", "coords"])
        self.assertEqual(dec3["extra_id"][2], 2250)
        self.assertEqual(dec3["extra_id"][3], [math.radians(30), math.radians(-12)])
        self.assertEqual(dec3["optional_temp"], [
            {"target_id": "field", "field_id": 2250, "exposure_seconds": 30, "legacy_group": 8},
            {"target_id": "coords", "field_id": None, "exposure_seconds": 30, "legacy_group": 8},
        ])
        with (root / "optional.csv").open(newline="") as stream:
            active_rows = list(csv.DictReader(stream))
        active_rows[1]["placement"] = "before"
        with (root / "optional.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=columns)
            writer.writeheader()
            writer.writerows(active_rows)
        mixed = build_options(self.profile, "2026-12-03")
        self.assertEqual(mixed["extra_name"], ["repeat", "repeat"])
        self.assertEqual([t["native_deferral"] for t in mixed["optional_temp"]], ["mixed_group_placement"] * 2)
        promoted = build_options(self.profile, "2026-12-03", explicit_temp_ids=["coords"])
        self.assertEqual(promoted["extra_name"], ["repeat", "repeat", "field"])
        following_night = build_options(self.profile, "2026-12-04")
        self.assertEqual(following_night["extra_name"], ["repeat", "repeat"])
        self.assertEqual([t["target_id"] for t in following_night["optional_temp"]], ["coords", "future"])

    def test_optional_selection_reasons_distinguish_gates_and_failed_visits(self):
        from wfst_strategy.native_wfst.scheduler import AutoSurvey

        def gate(altitude, proximity):
            return {"altitude_ok": altitude, "separation_ok": proximity}

        survey = AutoSurvey.__new__(AutoSurvey)
        survey.wf_filters = ["u", "r"]
        survey.ex_omissions = [{"targets": ["preflight"], "reason": "window", "band": "r"}]
        checks = {
            "no_visits": [], "low": [gate(False, True)], "far": [gate(True, False)],
            "low_and_far": [gate(False, False)], "mismatch": [gate(True, False), gate(False, True)],
            "preflight": [dict(gate(True, True), selected=True)],
        }
        survey.optional_temp = {name: dict(target_id=name, checks=rows, bands={}) for name, rows in checks.items()}
        survey.optional_temp["preflight"]["bands"]["u"] = dict(status="scheduled", visits=[{"row": 2}])
        output = {target["target_id"]: target["bands"] for target in survey.optional_results()}
        self.assertEqual([output[key]["r"]["reason"] for key in checks], [
            "no_candidate_period", "altitude_gate", "proximity_gate", "altitude_and_proximity_gates",
            "altitude_and_proximity_never_coincided", "window",
        ])
        self.assertEqual(output["preflight"]["u"]["status"], "scheduled")
        self.assertEqual(output["preflight"]["r"]["evidence"], survey.ex_omissions)

    def test_explicit_bands_and_group_layout(self):
        opts = build_options(self.profile, "2026-12-03", wf_bands=["u", "r"],
                             overrides={"wf_bands": ["g"], "excluded_dh_groups": [97]})
        self.assertEqual(opts["band_order"], {0: "u", 1: "r"})
        self.assertEqual(opts["DH_band_order"], {0: "g"})
        self.assertEqual(opts["dh_filters"], ["u", "g", "r"])
        self.assertEqual(opts["DH_group_num"], 2)
        self.assertEqual(opts["exgroups"], [97])
        self.assertEqual((opts["wf_exp_time"], opts["dh_exp_time"]), (45, 90))
        self.assertEqual(opts["dh_filter_change"], 280)
        opts = build_options(self.profile, "2026-12-04", wf_bands=["r"], dh_bands=["g"],
                             overrides={"recurring_programs": []})
        self.assertEqual(opts["band_order"], {0: "r"})
        self.assertEqual(opts["dh_filters"], ["g"])
        self.assertEqual(opts["extra_id"], [])
        self.assertEqual(opts["exgroups"], [96])

    def test_ex_site_and_nightly_limits(self):
        self.profile["period_planning"]["period_limits"] = {"EX": {"min_altitude_deg": 30}}
        self.assertEqual(altitude_limits(self.profile, "EX"), (30, 80))
        spec = {"instrument": {"min_altitude_deg": 25, "max_altitude_deg": 81},
                "period_limits": {"EX": {"min_altitude_deg": 31}}}
        self.assertEqual(altitude_limits(self.profile, "EX", spec), (31, 81))
        with self.assertRaises(ValueError):
            altitude_limits(self.profile, "EX", {"period_limits": {"EX": {"max_altitude_deg": 25}}})

    def test_rejects_invalid_options_before_generation(self):
        for overrides in ({"wf_bands": []}, {"dh_bands": ["u", "u"]}, {"wf_bands": ["x"]},
                          {"recurring_programs": ["temp"]}, {"excluded_dh_groups": [3]},
                          {"options": {"period_hours": 0}}, {"options": {"dh_per_period": 1.5}},
                          {"options": {"lookahead_gate": "false"}}, {"options": {"dh_alt_min": float("nan")}},
                          {"options": {"alt_upper_sci": 30}}, {"options": {"group_overhead": -1}}):
            with self.subTest(overrides=overrides), self.assertRaises(ValueError):
                build_options(self.profile, "2026-12-03", overrides=overrides)
