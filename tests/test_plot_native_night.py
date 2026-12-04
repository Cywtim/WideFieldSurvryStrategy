"""Check that native map labels and positions use the merged observing list."""

from datetime import date
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from wfst_strategy.plot_native_night import render_native_night


class NativeNightMapTests(unittest.TestCase):
    def test_uses_native_ra_and_declination_and_last_shutter_close(self):
        with TemporaryDirectory() as folder:
            source = Path(folder) / "night.csv"
            output = source.with_suffix(".png")
            source.write_text(",Unnamed: 0,0,1,2,3,4,5,6\n"
                              "0,0,NEP-7,2451545.5,23h00m00s,-05d30m00s,r,60,50\n"
                              "1,1,WF1088sci-1,2451545.4999,40.0,+7.5,u,42,50\n")
            profile = {"project": "WFST"}
            with patch("wfst_strategy.plot_native_night.render_daily_plan") as render:
                render_native_night(source, output, date(2000, 1, 1), profile,
                                    targets=[{"program": "EX.NEP", "log_name": "NEP-7"},
                                             {"program": "temp", "target_id": "WF1088sci-1"}])
            destination, draft, selected = render.call_args.args
            self.assertEqual((destination, selected), (output, profile))
            self.assertEqual((draft["night"], draft["status"]), ("2000-01-01", "Plan"))
            self.assertEqual(draft["start_utc"], "2000-01-01T23:59:51Z")
            self.assertEqual(draft["end_utc"], "2000-01-02T00:01:00Z")
            for row, (ra, dec, band) in zip(draft["exposures"], [(345, -5.5, "r"), (40, 7.5, "u")]):
                self.assertAlmostEqual(row["commanded_ra_deg"], ra)
                self.assertAlmostEqual(row["commanded_dec_deg"], dec)
                self.assertEqual(row["band"], band)
            # A bare grid command can be ordinary WF or a project temp at the same field.
            self.assertEqual([row["program"] for row in draft["exposures"]], ["EX.NEP", None])
