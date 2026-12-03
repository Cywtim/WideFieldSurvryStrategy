"""A failed publication must leave the two previously completed products usable."""

import os
import tempfile
import unittest
from datetime import date
from pathlib import Path
from unittest.mock import patch

from wfst_strategy.daily_update import daily_paths, write_daily_pair


class DailyPairTests(unittest.TestCase):
    def test_generic_plan_preserves_published_period_night(self):
        with tempfile.TemporaryDirectory() as directory:
            csv, png = daily_paths(Path(directory), date(2026, 12, 3))
            csv.parent.mkdir(parents=True)
            period = csv.parent / "obs_seq2layer_261203_update_10.csv"
            previous = {csv: b"nightly CSV", png: b"nightly PNG", period: b"period CSV"}
            for path, data in previous.items():
                path.write_bytes(data)
            with patch("wfst_strategy.daily_update.write_daily_csv"), \
                 patch("wfst_strategy.daily_update.render_daily_plan"):
                with self.assertRaisesRegex(ValueError, "contains period CSVs"):
                    write_daily_pair((csv, png), {}, {}, [])
            self.assertEqual({path: path.read_bytes() for path in csv.parent.iterdir()}, previous)

    def test_second_file_failure_preserves_previous_pair(self):
        with tempfile.TemporaryDirectory() as directory:
            csv, png = daily_paths(Path(directory), date(2026, 12, 3))
            csv.parent.mkdir(parents=True)
            csv.write_bytes(b"previous CSV")
            png.write_bytes(b"previous PNG")
            replace = os.replace

            def fail_on_png(src, dest):
                if dest == png:
                    raise OSError("test publication failure")
                replace(src, dest)

            def render(path, *args):
                path.write_bytes(b"new draft")

            with patch("wfst_strategy.daily_update.write_daily_csv", render), \
                 patch("wfst_strategy.daily_update.render_daily_plan", render), \
                 patch("wfst_strategy.daily_update.os.replace", fail_on_png):
                with self.assertRaisesRegex(OSError, "publication failure"):
                    write_daily_pair((csv, png), {}, {}, [])
            self.assertEqual(csv.read_bytes(), b"previous CSV")
            self.assertEqual(png.read_bytes(), b"previous PNG")
            self.assertEqual(set(csv.parent.iterdir()), {csv, png})
