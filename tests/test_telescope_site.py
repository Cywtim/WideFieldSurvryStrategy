"""Use the selected telescope site for solar windows, visibility and CSV altitudes."""

from datetime import date
import json
from pathlib import Path
import shutil
import tempfile
import unittest

from wfst_strategy.config import instant, load
from wfst_strategy.daily_csv import write_daily_csv
from wfst_strategy.history import report
from wfst_strategy.planner import allocation_window, plan


EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "wfst"
NIGHT = date(2026, 12, 2)


class TelescopeSiteTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        shutil.copytree(EXAMPLE, self.root / "telescope")
        self.path = self.root / "telescope" / "project.json"
        self.settings = json.loads(self.path.read_text())

    def configured_profile(self):
        self.path.write_text(json.dumps(self.settings))
        return load(self.path)

    def test_site_precedence_and_fallback_for_solar_window(self):
        profile, _ = self.configured_profile()
        lenghu = allocation_window(profile, night=NIGHT)
        # Move the same telescope 30 degrees east and keep its time zone.
        # Both solar crossings should now be approximately two hours earlier.
        self.settings["site"]["longitude_deg"] += 30
        profile, _ = self.configured_profile()
        east = allocation_window(profile, night=NIGHT)
        for original, shifted in zip(lenghu[1:], east[1:]):
            self.assertAlmostEqual((original - shifted).total_seconds(), 7200, delta=120)
        del self.settings["site"]
        profile, _ = self.configured_profile()
        self.assertEqual(allocation_window(profile, night=NIGHT), lenghu)

    def test_visibility_and_csv_use_same_fallback(self):
        def draft_csv(expected_site_source):
            profile, targets = self.configured_profile()
            history = report(profile, targets, self.path.parent / profile["exposures"], date(2026, 12, 1))
            draft = plan(profile, targets, history, instant("2026-12-02T13:00Z"), instant("2026-12-02T13:15Z"))
            self.assertEqual(draft["site_source"], expected_site_source)
            self.assertEqual(draft["site"]["elevation_m"], 4163)
            self.assertTrue(draft["exposures"])
            output = self.root / "daily.csv"
            write_daily_csv(output, draft, profile, targets)
            return output.read_bytes()

        configured = draft_csv("profile")
        del self.settings["site"]
        self.assertEqual(draft_csv("default_lenghu"), configured)

    def test_partial_site_reports_invalid_configuration(self):
        del self.settings["site"]["longitude_deg"]
        with self.assertRaisesRegex(ValueError, "longitude_deg|site"):
            profile, _ = self.configured_profile()
            allocation_window(profile, night=NIGHT)
