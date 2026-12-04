"""End-to-end checks for the registered and unpublished period-planning CLI paths."""
import csv
from datetime import datetime
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

try:
    from astropy.time import Time
except ImportError:
    Time = None


@unittest.skipUnless(Time, "period trials require the full astronomy dependencies")
class PeriodPlanCliTests(unittest.TestCase):
    def setUp(self):
        self.work = TemporaryDirectory()
        self.addCleanup(self.work.cleanup)
        self.root = Path(self.work.name)
        example = Path(__file__).resolve().parents[1] / "examples" / "wfst"
        self.project = self.root / "telescope"
        shutil.copytree(example, self.project)
        self.profile = self.project / "project.json"
        value = json.loads(self.profile.read_text())
        value.pop("daily_plot_reference", None)
        self.profile.write_text(json.dumps(value))
        self.obs = self.project / "obs" / "261203"
        self.obs.mkdir(parents=True, exist_ok=True)
        self.spec = self.root / "trial.json"
        self.spec.write_text(json.dumps({
            "period_kinds": {"0": "WF", "1": "DH"},
            "science_bands": {"WF": ["u", "r"], "DH": ["u", "g", "r"]},
            "instrument": {"readout_seconds": 1, "slew_seconds": 0, "filter_change_seconds": 5,
                           "min_altitude_deg": -90, "max_sun_altitude_deg": 90, "min_moon_separation_deg": 0},
        }))
        self.source_files = []
        self.full = self.obs / "261203_daily_update.csv"

    def invoke(self, *arguments, ok=True):
        result = subprocess.run([sys.executable, "-m", "wfst_strategy", "--profile", str(self.profile),
                                 *map(str, arguments)], capture_output=True, text=True)
        if ok:
            self.assertEqual(result.returncode, 0, result.stderr)
        else:
            self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
        return result

    def populate(self, include_ep):
        def exposure(name, hhmm, band, seconds):
            jd = Time(datetime.fromisoformat(f"2026-12-03T{hhmm}:00+08:00")).jd
            return [name, f"{jd:.10f}", "30", "20", band, seconds, 52]

        science = [[exposure("WF123sci-1", "20:25", "u", 60)],
                   [exposure("DHugr_test", "20:38", "r", 300), exposure("DHugr_test", "20:44", "r", 300)]]
        if include_ep:
            science[0].append(exposure("EP", "20:30", "r", 15))

        def write(path, rows):
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(("", "Unnamed: 0", *"0123456"))
                writer.writerows((i, i, *r) for i, r in enumerate(rows))

        with (self.obs / "index.csv").open("w", newline="") as f:
            index = csv.writer(f)
            index.writerow(("period", "filename", "exposures", "merged_first_data_row", "merged_last_data_row"))
            offset = 0
            for i, period in enumerate(science):
                path = self.obs / f"obs_seq2layer_261203_update_{i}.csv"
                write(path, period)
                self.source_files.append(path)
                index.writerow((i, path.name, len(period), offset + 1, offset + len(period)))
                offset += len(period)
        write(self.full, [r for p in science for r in p])

    def register(self):
        self.invoke("temp", "add", "--program", "temp", "--id", "EP", "--ra", 30, "--dec", 20,
                    "--start", "2026-12-03T20:55:00+08:00", "--end", "2026-12-03T21:00:00+08:00",
                    "--bands", "r", "u", "--seconds", 15, "--count", 2, "--ordered-bands",
                    "--max-gap-seconds", 20, "--min-altitude-deg", -90, "--max-altitude-deg", 90)

    def plan(self, output, *inputs, ok=True, target="EP"):
        return self.invoke("plan-periods", "--night", "2026-12-03", "--temp", target, "--spec", self.spec,
                           "--start", "2026-12-03T20:20:00+08:00", "--end", "2026-12-03T21:00:00+08:00",
                           "--output-dir", output, *inputs, ok=ok)

    def test_late_stored_request_preserves_science_and_writes_its_own_period(self):
        self.populate(include_ep=True)
        self.register()
        original = {p.name: p.read_bytes() for p in self.obs.iterdir()}
        out = self.project / "obs/trials/EP"
        self.plan(out, "--period-dir", self.obs)
        report = json.loads((out / "comparison.json").read_text())
        self.assertEqual(report["unplaced"], [])
        settings = json.loads((out / "trial-input.json").read_text())
        self.assertEqual(settings["requests"][0]["placement"], "auto")
        self.assertEqual(report["retained_science"]["expected"], 3)
        self.assertTrue(report["retained_science"]["same_order_and_count"])
        self.assertEqual(len(report["baseline"]["temp"]), 1)
        self.assertEqual(report["trial"]["exposures"], 7)
        visits = report["trial"]["temp"]
        self.assertEqual([r["band"] for r in visits], ["r", "r", "u", "u"])
        self.assertTrue(all(r["host_kind"] == "temp" and r["seconds"] == 15 for r in visits))
        opens = [datetime.fromisoformat(r["open_local"]) for r in visits]
        closes = [datetime.fromisoformat(r["close_local"]) for r in visits]
        self.assertGreaterEqual(opens[0], datetime.fromisoformat("2026-12-03T20:55:00+08:00"))
        self.assertLessEqual(closes[-1], datetime.fromisoformat("2026-12-03T21:00:00+08:00"))
        self.assertTrue(all(0 <= (b-a).total_seconds() <= 20 for a, b in zip(closes, opens[1:])))
        with (out / "index.csv").open() as stream:
            self.assertEqual([r["kind"] for r in csv.DictReader(stream)], ["WF", "DH", "temp"])
        self.assertEqual({p.name for p in out.glob("obs_seq2layer_*.png")},
                         {"obs_seq2layer_261203_0.png", "obs_seq2layer_261203_1.png"})
        self.assertTrue((out / "obs_seq2layer_261203_update_2.csv").is_file())
        self.assertEqual(original, {p.name: p.read_bytes() for p in self.obs.iterdir()})
        self.assertIn("outside the input schedule", self.plan(self.obs, "--period-dir", self.obs, ok=False).stderr)

        # Selecting a different request later keeps the independently scheduled EP period.
        self.invoke("temp", "add", "--program", "temp", "--id", "Next", "--ra", 30, "--dec", 20,
                    "--start", "2026-12-03T20:58:00+08:00", "--end", "2026-12-03T21:00:00+08:00",
                    "--bands", "u", "--seconds", 10)
        second = self.root / "another-trial"
        self.plan(second, "--period-dir", out, target="Next")
        follow = json.loads((second / "comparison.json").read_text())
        self.assertEqual(follow["unplaced"], [])
        self.assertEqual(follow["retained_science"]["actual"], 7)
        retained = [r for r in follow["trial"]["temp"] if r["object_name"] == "EP"]
        self.assertEqual([r["open_local"] for r in retained], [r["open_local"] for r in visits])
        self.assertEqual([r["object_name"] for r in follow["trial"]["temp"]].count("Next"), 1)

    def test_unpublished_native_run_accepts_new_target_and_rejects_mismatched_filters(self):
        self.populate(include_ep=False)
        self.register()
        inputs = ("--native-csv", self.full, "--native-period-csv", *self.source_files)
        out = self.root / "new-trial"
        self.plan(out, *inputs)
        report = json.loads((out / "comparison.json").read_text())
        self.assertEqual(report["baseline"]["temp"], [])
        self.assertEqual(len(report["trial"]["temp"]), 4)
        self.assertTrue(report["retained_science"]["same_order_and_count"])
        options = json.loads(self.spec.read_text())
        options["science_bands"]["WF"] = ["r"]
        self.spec.write_text(json.dumps(options))
        bad = self.root / "wrong-filters"
        self.assertIn("WF scaffold contains disallowed filters", self.plan(bad, "--period-dir", self.obs, ok=False).stderr)
        self.assertFalse(bad.exists())

    def test_registered_placement_can_be_bound_for_one_night(self):
        self.populate(include_ep=False)
        self.register()
        choices = {"r": 2, "u": 2}
        options = json.loads(self.spec.read_text())
        options["requests"] = [{"target_id": "EP", "placement": "auto", "boundary_by_band": choices}]
        self.spec.write_text(json.dumps(options))
        out = self.root / "picked"
        self.plan(out, "--period-dir", self.obs)
        chosen = json.loads((out / "trial-input.json").read_text())["requests"][0]
        self.assertEqual(chosen["boundary_by_band"], choices)
        self.assertEqual(chosen["exposure_seconds"], 15)
        report = json.loads((out / "comparison.json").read_text())
        self.assertEqual([p["boundary"] for p in report["placements"]], [2])
        saved = json.loads(self.invoke("temp", "list").stdout)["requests"][0]
        self.assertNotIn("boundary_by_band", saved["recipe"])
        self.assertEqual(saved["revision"], 1)
