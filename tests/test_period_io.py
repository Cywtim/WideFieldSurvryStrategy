"""Round-trip native science provenance through separate period-boundary trials."""

import csv
from datetime import date, timedelta
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

try:
    from wfst_strategy.period_io import load_periods, write_trial
except ImportError:
    load_periods = None


@unittest.skipUnless(load_periods, "native schedules require the full astronomy dependencies")
class PeriodIOTests(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.profile = {"_root": self.root, "project": "WFST", "timezone": "Asia/Shanghai"}
        self.night = date(2026, 12, 3)
        self.source = self.root / "obs" / "261203"
        self.source.mkdir(parents=True)
        self.source_name = "obs_seq2layer_261203_update_0.csv"
        self.final_name = "261203_daily_update.csv"
        self.rows = [
            ["EP", "2461378.002000000", "02h00m00s", "+10d00m00s", "u", "30", "50"],
            ["DHugr42sci", "2461378.003000000", "03h00m00s", "+15d00m00s", "u", "30", "45"],
            ["EP", "2461378.004000000", "02h00m00s", "+10d00m00s", "r", "30", "48"]]
        self.targets = [dict(program="DH", field_id="42", log_name="DHugr_D", ra_deg=46., dec_deg=16.)]
        self.final = [r.copy() for r in self.rows]
        self.final[1][0:4] = ["DHugr_D", self.rows[1][1], "46", "16"]
        self.write(self.source_name, self.rows)
        self.write(self.final_name, self.final)
        (self.source / "index.csv").write_text("period,filename,exposures,merged_first_data_row,merged_last_data_row\n"
                                              f"0,{self.source_name},3,1,3\n")

    def write(self, name, rows):
        with (self.source / name).open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("", "Unnamed: 0", *"0123456"))
            writer.writerows((i, i, *row) for i, row in enumerate(rows))

    def load(self):
        return load_periods(self.source, self.night, self.profile, self.targets, ["EP"])

    def test_remove_existing_visits_retime_recompute_and_preserve_dh_identity(self):
        loaded = self.load()
        period, = loaded["periods"]
        science, = period["rows"]
        self.assertEqual(period["kind"], "DH")
        self.assertEqual([r["source_row"] for r in loaded["removed"]], [1, 3])
        self.assertTrue(science["released_before"])
        self.assertEqual(science["released_start"], loaded["removed"][0]["start"])
        original = {p.name: p.read_bytes() for p in self.source.iterdir()}
        later = dict(science, start=science["start"] + timedelta(seconds=65))
        temp = dict(target_id="EP", object_name="EP", band="r", ra_deg=30., dec_deg=10.,
                    seconds=30., start=science["start"])
        result = dict(periods=[dict(id="new", kind="temp", rows=[temp]), dict(period, rows=[later])])
        with patch("wfst_strategy.period_io.render_daily_plan",
                   side_effect=lambda path, draft, profile: path.write_bytes(b"plot")) as render:
            out = write_trial(self.root / "obs/trials/EP", self.night, self.profile, loaded, result,
                              reports={"comparison.json": {"baseline": 3}})
        self.assertEqual(render.call_count, 3)
        self.assertEqual(original, {p.name: p.read_bytes() for p in self.source.iterdir()})
        reread = load_periods(out, self.night, self.profile, self.targets, [])
        self.assertEqual([p["kind"] for p in reread["periods"]], ["temp", "DH"])
        row, = reread["periods"][1]["rows"]
        self.assertEqual(row["raw_native"][0], "DHugr42sci")
        self.assertEqual(row["final_native"][0], "DHugr_D")
        self.assertAlmostEqual(row["ra_deg"], 46)
        self.assertAlmostEqual((row["start"] - later["start"]).total_seconds(), 0, places=3)
        self.assertNotEqual(row["final_native"][6], self.final[1][6])
        self.assertEqual(row["raw_native"][2:4], tuple(self.rows[1][2:4]))
        self.assertNotEqual(row["raw_native"][6], row["final_native"][6])

    def test_unplaced_temp_only_trial_has_an_empty_list_and_report(self):
        loaded = load_periods(self.source, self.night, self.profile, self.targets,
                              [r[0] for r in self.final])
        self.assertEqual(loaded["periods"], [])
        dest = self.root / "empty-trial"
        with patch("wfst_strategy.period_io.render_daily_plan") as render:
            write_trial(dest, self.night, self.profile, loaded, {"periods": []},
                        reports={"comparison.json": {"status": "partial"}})
        self.assertEqual(render.call_args.args[1]["exposures"], [])
        with (dest / self.final_name).open() as stream:
            self.assertEqual(list(csv.DictReader(stream)), [])
        self.assertTrue((dest / "comparison.json").is_file())

    def test_reject_mixed_source_and_misnumbered_index(self):
        self.final[1][4] = "r"
        self.write(self.final_name, self.final)
        with self.assertRaisesRegex(ValueError, "exposure mismatch"):
            self.load()
        self.final[1][4] = "u"
        self.write(self.final_name, self.final)
        index = self.source / "index.csv"
        index.write_text(index.read_text().replace(",3,1,3", ",3,2,4"))
        with self.assertRaisesRegex(ValueError, "Invalid period index"):
            self.load()

    def test_protect_source_official_nights_and_existing_trials(self):
        loaded = self.load()
        result = {"periods": loaded["periods"]}
        for destination in (self.source, self.source / "test", self.root / "obs/261204/test"):
            with self.assertRaisesRegex(ValueError, "trial directory"):
                write_trial(destination, self.night, self.profile, loaded, result)
        destination = self.root / "trial"
        destination.mkdir()
        (destination / "notes.txt").write_text("keep")
        with self.assertRaisesRegex(ValueError, "not empty"):
            write_trial(destination, self.night, self.profile, loaded, result)
        with patch("wfst_strategy.period_io.render_daily_plan", side_effect=RuntimeError):
            with self.assertRaises(RuntimeError):
                write_trial(self.root / "failed", self.night, self.profile, loaded, result)
        self.assertFalse((self.root / "failed").exists())
