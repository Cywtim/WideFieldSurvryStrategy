"""Exercise native period delivery with explicit run inputs and a temporary archive."""

import csv
import io
import os
from contextlib import redirect_stderr
from datetime import date
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

try:
    import astropy
    from PIL import Image
except ImportError:
    astropy = None

from wfst_strategy.publish_periods import publish


@unittest.skipUnless(astropy, "native delivery needs the full plotting dependencies")
class TestNativeDelivery(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.profile = {"_root": self.root, "timezone": "Asia/Shanghai", "night_boundary_hour": 12,
                        "instrument": {"filter_change_seconds": 40}}
        self.night = date(2026, 12, 3)
        self.directory = self.root / "obs" / "261203"
        self.final = self.root / "obs_seq2layer_261203_update.csv"
        self.png = self.root / "261203_daily_update.png"
        Image.new("RGB", (5, 5)).save(self.png)

    def write(self, path, rows):
        with path.open("w", newline="") as f:
            out = csv.writer(f)
            out.writerow(("", "Unnamed: 0", *"0123456"))
            for i, row in enumerate(rows):
                out.writerow((i, i, *row))

    def make_run(self, count):
        periods = []
        rows = []
        for i in range(count):
            path = self.root / f"obs_seq2layer_261203_update_{i}.csv"
            row = ["WF452sci", str(2461378.0 + i / 1440), "01h23m45s", "+01d23m45s", "u", "30", "42"]
            rows.append(row)
            self.write(path, [row])
            periods.append(path)
        self.write(self.final, rows)
        return periods, rows

    def publish(self, periods, *, targets=(), pngs=()):
        return publish(self.profile, targets, self.night, self.final, self.png, periods, pngs)

    def test_numeric_order_index_and_same_run(self):
        periods, _ = self.make_run(12)
        self.directory.mkdir(parents=True)
        (self.directory / "operator.txt").write_text("retain")
        pngs = []
        for i in range(len(periods)):
            p = self.root / f"obs_seq2layer_261203_{i}.png"
            p.write_bytes(self.png.read_bytes())
            pngs.append(p)
        self.assertEqual(self.publish(sorted(periods), pngs=pngs[::-1]), self.directory)
        index = self.directory / "index.csv"
        with index.open() as f:
            indexed = list(csv.DictReader(f))
        self.assertEqual([row["filename"] for row in indexed], [p.name for p in periods])
        self.assertEqual(indexed[11]["merged_first_data_row"], "12")
        self.assertEqual(indexed[0]["last_shutter_close_utc"], "2026-12-03T12:00:30.000+00:00")
        before = index.stat().st_ino
        self.publish(periods)
        self.assertEqual(index.stat().st_ino, before)
        self.assertEqual((self.directory / "operator.txt").read_text(), "retain")
        self.assertEqual((self.directory / pngs[-1].name).read_bytes(), self.png.read_bytes())

    def test_night_defaults_to_local_observing_date_after_midnight(self):
        periods, rows = self.make_run(1)
        # 2026-12-03 18:00 UTC is 02:00 local on December 4.
        rows[0][1] = "2461378.25"
        self.write(periods[0], rows)
        self.write(self.final, rows)
        result = publish(self.profile, [], None, self.final, self.png, periods)
        self.assertEqual(result, self.directory)
        self.assertTrue((result / self.png.name).is_file())

    def test_single_period_and_conflicting_official_pair(self):
        periods, _ = self.make_run(1)
        self.directory.mkdir(parents=True)
        previous = self.directory / "261203_daily_update.csv"
        previous.write_bytes(b"previous allocation")
        with self.assertRaisesRegex(ValueError, "differs"):
            self.publish(periods)
        self.assertEqual(list(self.directory.iterdir()), [previous])
        self.assertEqual(previous.read_bytes(), b"previous allocation")
        previous.write_bytes(self.final.read_bytes())
        self.publish(periods)
        self.assertTrue((self.directory / periods[0].name).is_file())

    def test_explicit_shorter_replacement_and_rollback(self):
        periods, _ = self.make_run(3)
        pngs = [self.root / f"obs_seq2layer_261203_{i}.png" for i in range(3)]
        for png in pngs:
            png.write_bytes(self.png.read_bytes())
        self.publish(periods, pngs=pngs)
        operator = self.directory / "operator-notes.txt"
        operator.write_text("keep")
        before = {p.name: p.read_bytes() for p in self.directory.iterdir()}
        periods, _ = self.make_run(1)
        with self.assertRaisesRegex(ValueError, "outside the supplied run"):
            self.publish(periods)

        # Fail during retirement after the merged CSV and the index were replaced.
        unlink = Path.unlink
        calls = []
        def fail_once(path, *args, **kwargs):
            if path.parent == self.directory:
                calls.append(path)
                if len(calls) == 2:
                    raise OSError("simulated retirement error")
            return unlink(path, *args, **kwargs)
        args = (self.profile, [], self.night, self.final, self.png, periods)
        with patch.object(Path, "unlink", fail_once), self.assertRaisesRegex(OSError, "retirement"):
            publish(*args, replace=True)
        self.assertEqual({p.name: p.read_bytes() for p in self.directory.iterdir()}, before)
        publish(*args, replace=True)
        self.assertEqual({p.name for p in self.directory.iterdir()}, {
            "obs_seq2layer_261203_update_0.csv", "261203_daily_update.csv", "261203_daily_update.png",
            "index.csv", "operator-notes.txt"})
        self.assertEqual((self.directory / "261203_daily_update.csv").read_bytes(), self.final.read_bytes())
        self.assertEqual(operator.read_text(), "keep")

    def test_missing_period_wrong_date_invalid_image_and_out_of_night(self):
        periods, rows = self.make_run(3)
        for selection in ([periods[0], periods[2]], [periods[0], periods[0]], periods[:-1]):
            with self.assertRaises(ValueError):
                self.publish(selection)
        wrong = self.root / "obs_seq2layer_261129_update_0.csv"
        wrong.write_bytes(periods[0].read_bytes())
        with self.assertRaisesRegex(ValueError, "filename"):
            self.publish([wrong])
        self.png.write_bytes(b"truncated")
        with self.assertRaises(OSError):
            self.publish(periods)
        Image.new("RGB", (5, 5)).save(self.png)
        rows[0][1] = str(float(rows[0][1]) - 1)
        self.write(periods[0], [rows[0]])
        self.write(self.final, rows)
        with self.assertRaisesRegex(ValueError, "outside observing night"):
            self.publish(periods)
        self.assertFalse(self.directory.exists())

    def test_mixed_run_dh_translation_and_filter_gap(self):
        periods, rows = self.make_run(2)
        rows[0][0] = "DHugr42sci"
        self.write(periods[0], rows[:1])
        rows[0][0], rows[0][2], rows[0][3] = "DHugr_example", "02h00m00s", "+10d00m00s"
        self.write(self.final, rows)
        field = {"program": "DH", "field_id": "42", "log_name": "DHugr_example", "ra_deg": 30, "dec_deg": 10}
        with self.assertRaisesRegex(ValueError, "differs"):
            self.publish(periods, targets=[dict(field, field_id="99")])
        with self.assertRaisesRegex(ValueError, "differs"):
            self.publish(periods, targets=[dict(field, dec_deg=8)])
        rows[1][4] = "g"
        self.write(periods[1], rows[1:])
        self.write(self.final, rows)
        with redirect_stderr(io.StringIO()) as advisory:
            self.publish(periods, targets=[field])
        self.assertIn("Timing advisory", advisory.getvalue())
        self.assertIn("DHugr42sci", (self.directory / periods[0].name).read_text())

    def test_optional_png_and_rollback(self):
        periods, _ = self.make_run(1)
        def render(csv_path, png_path, night, profile, *, targets):
            self.assertEqual(csv_path.read_bytes(), self.final.read_bytes())
            png_path.write_bytes(self.png.read_bytes())
        call = Mock(side_effect=render)
        module = SimpleNamespace(render_native_night=call)
        with patch.dict(sys.modules, {"wfst_strategy.plot_native_night": module}):
            publish(self.profile, [], self.night, self.final, None, periods)
        call.assert_called_once()
        for item in self.directory.iterdir():
            item.unlink()
        link = os.link
        calls = []
        def fail(src, dest):
            calls.append(dest)
            if len(calls) == 2:
                raise OSError("simulated interrupted publish")
            link(src, dest)
        with patch("wfst_strategy.publish_periods.os.link", side_effect=fail):
            with self.assertRaisesRegex(OSError, "simulated"):
                self.publish(periods)
        self.assertEqual(list(self.directory.iterdir()), [])
