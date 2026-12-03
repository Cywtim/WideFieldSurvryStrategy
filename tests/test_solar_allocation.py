"""Exercise solar defaults and explicit allocations through the plan CLI."""

import json
import shutil
import sys
import tempfile
import unittest
from datetime import datetime
from pathlib import Path
from unittest.mock import patch
from zoneinfo import ZoneInfo

from wfst_strategy import __main__ as cli


EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "wfst"
LOCAL = ZoneInfo("Asia/Shanghai")
NIGHT = "2026-12-02"
# Saved output of WFST_daily_update_full_night.ipynb for the Lenghu site.
DUSK = datetime(2026, 12, 2, 20, 2, 56, tzinfo=LOCAL)
DAWN = datetime(2026, 12, 3, 7, 5, 3, tzinfo=LOCAL)


class SolarAllocationTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.profile = self.root / "wfst" / "project.json"
        shutil.copytree(EXAMPLE, self.profile.parent)

    def draft(self, *options):
        output = self.root / "draft.json"
        argv = ["survey-strategy", "--profile", str(self.profile), "plan",
                *options, "--output", str(output)]
        # Exercise the real CLI, ephemeris, and planner. Rendering and per-field
        # visibility are independent of the choice of allocation boundaries.
        with patch.object(sys, "argv", argv), \
             patch("wfst_strategy.daily_update.write_daily_pair"), \
             patch("wfst_strategy.planner.feasible_windows",
                   side_effect=lambda site, limits, start, end, positions: {key: [] for key in positions}):
            cli.run(cli.arguments())
        return json.loads(output.read_text())

    def assert_time(self, value, expected, tolerance=0):
        actual = datetime.fromisoformat(value)
        self.assertLessEqual(abs((actual - expected).total_seconds()), tolerance)

    def test_notebook_window_and_daily_product_date(self):
        result = self.draft("--night", NIGHT)
        self.assert_time(result["start_utc"], DUSK, tolerance=2)
        self.assert_time(result["end_utc"], DAWN, tolerance=2)
        self.assertEqual(result["night"], NIGHT)
        expected = self.profile.parent.resolve() / "obs" / "261202" / "261202_daily_update.csv"
        self.assertEqual(Path(result["daily_update"]["csv"]), expected)

    def test_start_or_end_after_midnight_refers_to_preceding_evening(self):
        override = datetime(2026, 12, 3, 2, 15, tzinfo=LOCAL)
        for flag in ("--start", "--end"):
            with self.subTest(flag=flag):
                result = self.draft(flag, override.isoformat())
                self.assertEqual(result["night"], NIGHT)
                self.assert_time(result["start_utc"], override if flag == "--start" else DUSK,
                                 tolerance=0 if flag == "--start" else 2)
                self.assert_time(result["end_utc"], override if flag == "--end" else DAWN,
                                 tolerance=0 if flag == "--end" else 2)

    def test_no_options_uses_current_site_calendar_date(self):
        # Before local noon the previous observing night is still the history
        # label, but the notebook's default selects this evening's solar window.
        with patch("wfst_strategy.planner.datetime", wraps=datetime) as clock:
            clock.now.return_value = datetime(2026, 12, 2, 3, 0, tzinfo=LOCAL)
            result = self.draft()
        clock.now.assert_called_once_with(LOCAL)
        self.assertEqual(result["night"], NIGHT)

    def test_profile_can_select_different_solar_threshold(self):
        profile = json.loads(self.profile.read_text())
        profile["night_sun_altitude_deg"] = -12
        self.profile.write_text(json.dumps(profile))
        result = self.draft("--night", NIGHT)
        self.assert_time(result["start_utc"], datetime(2026, 12, 2, 19, 25, 38, tzinfo=LOCAL), 2)
        self.assert_time(result["end_utc"], datetime(2026, 12, 3, 7, 42, 23, tzinfo=LOCAL), 2)

    def test_polar_day_requires_explicit_allocation(self):
        profile = json.loads(self.profile.read_text())
        profile["site"]["latitude_deg"] = 89
        self.profile.write_text(json.dumps(profile))
        with self.assertRaisesRegex(ValueError, "No solar window"):
            self.draft("--night", "2026-06-21")
        start = datetime(2026, 6, 21, 20, tzinfo=LOCAL)
        end = datetime(2026, 6, 21, 21, tzinfo=LOCAL)
        result = self.draft("--start", start.isoformat(), "--end", end.isoformat())
        self.assert_time(result["start_utc"], start)
        self.assert_time(result["end_utc"], end)

    def test_explicit_bounds_must_fit_the_named_night(self):
        with self.assertRaisesRegex(ValueError, "observing night"):
            self.draft("--night", NIGHT, "--start", "2026-12-03T20:00:00+08:00",
                       "--end", "2026-12-03T21:00:00+08:00")
