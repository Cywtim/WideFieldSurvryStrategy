"""Regression cases for shared visit clocks and WFST ingestion."""
import csv
import json
import shutil
import unittest
from datetime import date
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

from wfst_strategy.config import load
from wfst_strategy.history import EXPOSURE_COLUMNS, report, validate_exposures
from wfst_strategy.import_wfst import convert


class SurveyHistoryTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.log = self.root / "history.csv"
        self.policy = {"kind": "grid", "bands": ["g", "r"], "cadence_nights": [3, 4],
                       "freshness_nights": 2, "exposure_seconds": 60,
                       "exposures_per_band": 1, "visit_rule": "any"}
        self.profile = {"project": "sample", "revision": "1", "timezone": "Asia/Shanghai",
                        "programs": {"science": self.policy}, "complete_nights": ["2026-12-01"]}
        self.targets = [{"program": "science", "target_id": "1850", "ra_deg": 20., "dec_deg": 40.}]

    def write(self, rows, project=None):
        with self.log.open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(list(EXPOSURE_COLUMNS) + (["project"] if project is not None else []))
            for exposure, stamp, band, seconds, quality in rows:
                base = [exposure, stamp, "science", "1850", band, seconds, quality]
                writer.writerow(base + ([project] if project is not None else []))

    def history(self, day=2, start=1):
        return report(self.profile, self.targets, self.log, date(2026, 12, day), date(2026, 12, start))

    def test_duplicate_and_incomplete(self):
        observation = ["A", "2026-12-01T18:00:00Z", "g", 60, "accepted"]
        self.write([observation, observation, ["B", "2026-12-02T16:00:00Z", "r", 60, "pending"]])
        h = self.history()
        r = h["rows"][0]
        self.assertEqual(h["duplicate_rows"], 1)
        self.assertEqual(h["incomplete_nights"], ["2026-12-02"])
        self.assertEqual((r["accepted_exposures"], r["visit_nights"]), (1, 1))
        self.assertEqual((r["last_visit"], r["due_from"], r["due_by"]),
                         ("2026-12-01", "2026-12-04", "2026-12-05"))
        self.assertFalse(r["last_visit_confirmed_latest"])
        self.assertIsNone(r["observed_night_fraction"])
        self.assertTrue(r["bands"]["g"]["fresh"])
        self.assertIsNone(r["bands"]["r"]["fresh"])
        self.assertEqual(h["fresh_pointing_counts"]["science"]["all_bands"]["unknown"], 1)
        self.profile["complete_nights"].append("2026-12-02")
        r = self.history()["rows"][0]
        self.assertTrue(r["bands"]["g"]["counts_complete"])
        self.assertFalse(r["bands"]["r"]["counts_complete"])

    def test_completed_visit_and_partial_sequence(self):
        self.policy["visit_rule"] = "sequence"
        self.policy["exposures_per_band"] = 2
        rows = [[str(i), "2026-12-02T03:00:00+08:00", b, s, "accepted"]
                for i, (b, s) in enumerate([("g", 60), ("r", 60), ("g", 60), ("r", 30)])]
        self.write(rows)
        r = self.history(1)["rows"][0]
        self.assertEqual((r["observed_nights"], r["visit_nights"]), (1, 0))
        self.assertEqual(r["bands"]["r"]["accepted_seconds"], 90)
        self.assertIsNone(r["due_from"])
        self.write(rows + [["E", "2026-12-02T05:00:00+08:00", "r", 65, "accepted"]])
        r = self.history(1)["rows"][0]
        self.assertEqual(r["visit_nights"], 1)
        self.assertEqual(r["observed_night_fraction"], 1)
        self.assertTrue(r["last_visit_confirmed_latest"])

    def test_temp_recipe_edit_preserves_observed_band(self):
        self.policy["kind"] = "temp"
        self.policy["visit_rule"] = "sequence"
        self.targets[0]["recipe"] = {"bands": ["i"], "exposure_seconds": 90, "exposures_per_band": 2}
        self.write([["old", "2026-12-01T13:00:00Z", "z", 30, "accepted"],
                    ["new", "2026-12-01T13:02:00Z", "i", 90, "accepted"]])
        r = self.history(1)["rows"][0]
        self.assertEqual(r["accepted_exposures"], 2)
        self.assertEqual(r["visit_nights"], 0)
        self.assertTrue(r["bands"]["i"]["in_current_recipe"])
        self.assertFalse(r["bands"]["z"]["in_current_recipe"])

    def test_temp_only_credits_exposures_fully_inside_window(self):
        self.policy.update(kind="temp", bands=["r"])
        self.targets[0].update(window_start="2026-12-01T12:00:00Z",
                               window_end="2026-12-01T13:00:00Z")
        outside = [["early", "2026-12-01T11:59:59Z", "r", 60, "accepted"],
                   ["straddles", "2026-12-01T12:59:01Z", "r", 60, "accepted"]]
        inside = ["fits", "2026-12-01T12:59:00Z", "r", 60, "accepted"]
        for rule in ("sequence", "any"):
            with self.subTest(rule=rule):
                self.policy["visit_rule"] = rule
                self.write(outside)
                row = self.history(1)["rows"][0]
                self.assertEqual(row["accepted_exposures"], 2)
                self.assertEqual(row["outside_request_window_accepted"], 2)
                self.assertEqual(row["observed_nights"], 1)
                self.assertEqual(row["visit_nights"], 0)
                self.assertIsNone(row["last_visit"])
                self.assertIsNone(row["bands"]["r"]["last_good"])
                self.write(outside + [inside])
                row = self.history(1)["rows"][0]
                self.assertEqual(row["last_visit"], "2026-12-01")
                self.assertEqual(row["visit_nights"], 1)

    def test_conflicting_id_and_project_mismatch(self):
        row = ["x", "2026-12-01T11:00:00Z", "r", 60, "accepted"]
        self.write([row, row[:-1] + ["pending"]])
        with self.assertRaisesRegex(ValueError, "conflicting rows"):
            self.history()
        self.write([row], project="another")
        with self.assertRaisesRegex(ValueError, "belongs to project"):
            self.history()
        self.write([row])
        lines = self.log.read_text().splitlines()
        self.log.write_text(lines[0] + ",grid_version\n" + lines[1] + ",old\n")
        self.targets[0]["grid_version"] = "new"
        with self.assertRaisesRegex(ValueError, "grid_version mismatch"):
            self.history()

    def test_wfst_adapter_selection_and_output_protection(self):
        targets = self.root / "targets.csv"
        targets.write_text("program,target_id,log_name\nscience,1850,\nEX,NEP-6,NEP-6\n")
        raw = self.root / "raw.csv"
        raw.write_text("ID,Object,Filter,ExposureTime,Ellipticity,FWHM,Background,N_Sources\n"
                       "SCI261201_23_59_00,WF1850sci-1,r,30,0.1,1,1000,701\n"
                       "SCI261202_00_01_00,focus-WF1850sci,r,30,0.1,1,1000,701\n"
                       "SCI261202_00_02_00,WF1850sci-M31,r,30,0.1,1,1000,701\n"
                       "SCI261202_00_03_00,NEP-6,r,60,0.1,,1000,701\n")
        args = SimpleNamespace(targets=targets, input=raw, output=self.log,
                               project="sample", id_timezone="Asia/Shanghai", wf_program="science",
                               min_sources=700, max_ellipticity=.15, max_fwhm=2.5, max_background=7000)
        summary = convert(args)
        self.assertEqual(summary["counts"], {"input": 4, "written": 2, "accepted": 1,
                         "rejected": 0, "pending": 1, "skipped_focus": 1, "skipped_unmapped": 1})
        with self.log.open(newline="") as f:
            records = list(csv.DictReader(f))
        self.assertEqual(records[0]["observed_at"], "2026-12-01T15:59:00+00:00")
        self.assertEqual(records[1]["target_id"], "NEP-6")
        self.assertEqual(records[1]["project"], "sample")
        original = raw.read_bytes()
        args.output = raw
        with self.assertRaisesRegex(ValueError, "output must differ"):
            convert(args)
        self.assertEqual(raw.read_bytes(), original)

    def test_wfst_profile_binds_import_to_survey_grid(self):
        fixture = Path(__file__).resolve().parents[1] / "examples" / "wfst"
        folder = self.root / "wfst"
        shutil.copytree(fixture, folder)
        path = folder / "project.json"
        args = SimpleNamespace(input=folder / "night_excerpt.csv", profile=path, project=None,
                               targets=None, output=self.log, wf_program="WF", id_timezone="Asia/Shanghai",
                               min_sources=700, max_ellipticity=.15, max_fwhm=2.5, max_background=7000)
        convert(args)
        profile, targets = load(path)
        validate_exposures(profile, targets, self.log)
        with self.log.open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        self.assertTrue(any(r["grid_version"] and r["grid"] for r in rows))
        self.assertTrue(all(r["project"] == profile["project"] for r in rows))
        self.assertTrue(all(not r["grid_version"] for r in rows if r["program"] == "EX"))
        spec = json.loads(path.read_text())
        spec["grids"]["wide"]["version"] = "a-new-layout"
        path.write_text(json.dumps(spec))
        with self.assertRaisesRegex(ValueError, "grid_version mismatch"):
            validate_exposures(*load(path), self.log)
        args.targets = folder / "grid.csv"
        with self.assertRaisesRegex(ValueError, "--targets must match"):
            convert(args)
        args.targets = folder / "targets.csv"
        args.project = "wrong"
        with self.assertRaisesRegex(ValueError, "--project must match"):
            convert(args)


if __name__ == "__main__":
    unittest.main()
