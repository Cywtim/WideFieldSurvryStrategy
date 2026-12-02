"""Check column and coordinate compatibility with the WFST full-night CSV."""

import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import astropy.units as u
from astropy.coordinates import AltAz, EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

from wfst_strategy.config import load
from wfst_strategy.daily_csv import write_daily_csv


EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
HEADER = ["", "Unnamed: 0", "0", "1", "2", "3", "4", "5", "6"]


def exposure(target, stamp, ra, dec):
    return {
        "program": target["program"], "target_id": target["target_id"], "start_utc": stamp,
        "commanded_ra_deg": ra, "commanded_dec_deg": dec, "band": "r", "seconds": 30.25,
    }


class DailyCsvTest(unittest.TestCase):
    def export(self, profile, targets, rows):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "daily.csv"
            with patch("socket.socket.connect", side_effect=AssertionError("unexpected network access")) as connect:
                write_daily_csv(path, {"exposures": rows}, profile, targets)
                connect.assert_not_called()
            with path.open(newline="") as file:
                return list(csv.reader(file))

    def test_wfst_names_and_order(self):
        profile, targets = load(EXAMPLES / "wfst/project.json")
        by_key = {(t["program"], t["target_id"]): t for t in targets}
        chosen = [by_key[key] for key in [("WF", "1850"), ("WF", "854"), ("DH", "a36-1-01"), ("EX", "NEP-4")]]
        chosen[1]["dither_east_arcsec"] = 60
        rows = [exposure(t, f"2023-12-01T13:0{i}:00Z", t["ra_deg"], t["dec_deg"])
                for i, t in enumerate(chosen)]
        header, *body = self.export(profile, targets, rows)
        self.assertEqual(header, HEADER)
        self.assertEqual([r[:3] for r in body],
                         [[str(i), str(i), name] for i, name in enumerate(
                             ["WF1850sci-1", "WF854sci-2", "DHugr_a36-1-01", "NEP-4"])])
        self.assertEqual([len(r) for r in body], [9] * len(rows))

    def test_other_instrument_and_commanded_position_at_start(self):
        profile, targets = load(EXAMPLES / "independent/project.json")
        first = {**targets[0], "program": "WF", "target_id": "1850"}
        second = {**targets[0], "program": "EX/Deep", "target_id": "1850"}
        # Supply offset-aware input to check that JD is UTC, independent of the profile time zone.
        stamp = "2023-12-08T23:45:00-03:00"
        rows = [exposure(t, stamp, 18.75, -0.125) for t in [first, second]]
        _, a, b = self.export(profile, [first, second], rows)
        self.assertEqual([a[2], b[2]], ["WF/1850", "EX%2FDeep/1850"])
        time = Time("2023-12-09T02:45:00", scale="utc")
        self.assertAlmostEqual(float(a[3]), time.jd, places=8)
        self.assertEqual(a[4:8], ["01h15m00.00000000s", "-00d07m30.00000000s", "r", "30.25"])
        site = profile["site"]
        earth = EarthLocation.from_geodetic(site["longitude_deg"], site["latitude_deg"], site["elevation_m"])
        position = SkyCoord(18.75 * u.deg, -0.125 * u.deg)
        with iers.conf.set_temp("auto_download", False), iers.conf.set_temp("auto_max_age", None):
            expected = position.transform_to(AltAz(obstime=time, location=earth)).alt.deg
        self.assertAlmostEqual(float(a[8]), expected, places=8)

    def test_empty_night_has_header(self):
        self.assertEqual(self.export({}, [], []), [HEADER])
