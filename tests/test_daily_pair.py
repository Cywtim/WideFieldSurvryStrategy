"""A failed publication must leave the two previously completed products usable."""

import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from wfst_strategy.daily_update import write_daily_pair


class DailyPairTests(unittest.TestCase):
    def test_second_file_failure_preserves_previous_pair(self):
        with tempfile.TemporaryDirectory() as directory:
            csv = Path(directory) / "night.csv"
            png = csv.with_suffix(".png")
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
