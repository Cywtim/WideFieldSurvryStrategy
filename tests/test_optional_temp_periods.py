"""Native optional visits retain their identity when an explicit request retimes the night."""

import csv
from datetime import datetime, timedelta, timezone
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

try:
    import astropy.units as u
    from astropy.coordinates import AltAz, SkyCoord
    from astropy.time import Time
    from astropy.utils import iers
    from wfst_strategy.config import telescope_site
    from wfst_strategy.location import earth_location
    from wfst_strategy.period_plan import evaluate_period_plan
except ImportError:
    evaluate_period_plan = None


@unittest.skipUnless(evaluate_period_plan, "native periods require astronomy dependencies")
class OptionalTempPeriodTests(unittest.TestCase):
    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.start = datetime(2026, 12, 3, 12, tzinfo=timezone.utc)
        self.profile = {
            "project": "test", "revision": "1", "timezone": "Asia/Shanghai",
            "instrument": {"min_altitude_deg": -90, "max_altitude_deg": 90,
                           "max_sun_altitude_deg": 90, "min_moon_separation_deg": 0,
                           "readout_seconds": 0, "filter_change_seconds": 0, "slew_seconds": 0},
        }
        self.targets = [{"program": "EX.NEP", "log_name": "NEP-4"}]
        self.optional_name = "WF2250sci-1"
        self.optional = [{"target_id": "WF2250sci", "bands": {"u": {
            "status": "scheduled", "visits": [{"period": 0, "row": 1, "object_name": self.optional_name}]
        }}}]
        self.request = {"target_id": "EP", "ra_deg": 30, "dec_deg": 80, "bands": ["u"],
                        "exposure_seconds": 45, "boundary_by_band": {"u": 0}}

    def write_inputs(self, first, optional_dec, optional_ra=30):
        def exposure(name, offset, dec, ra=30):
            time = Time(self.start + timedelta(seconds=offset)).jd
            return [name, f"{time:.11f}", str(ra), str(dec), "u", 15, 40]

        def write(name, exposures):
            with (self.root / name).open("w", newline="") as stream:
                out = csv.writer(stream)
                out.writerow(("", "Unnamed: 0", *"0123456"))
                out.writerows((i, i, *row) for i, row in enumerate(exposures))

        # The same native name occurs in a later, ordinary WF sweep.
        periods = [[exposure(first, 10, 80), exposure(self.optional_name, 40, optional_dec, optional_ra)],
                   [exposure(self.optional_name, 180, optional_dec, optional_ra)]]
        write("261203_daily_update.csv", [row for period in periods for row in period])
        with (self.root / "index.csv").open("w", newline="") as stream:
            index = csv.writer(stream)
            index.writerow(("period", "filename", "exposures", "merged_first_data_row", "merged_last_data_row"))
            offset = 0
            for i, period in enumerate(periods):
                filename = f"period{i}.csv"
                write(filename, period)
                index.writerow((i, filename, len(period), offset + 1, offset + len(period)))
                offset += len(period)

    def evaluate(self, limits=None):
        spec = {"requests": [self.request], "period_limits": limits or {}}
        _, _, reports = evaluate_period_plan(self.profile, self.targets, self.start.date(),
                                              self.start, self.start + timedelta(minutes=5),
                                              spec, [], self.root, {}, generated=True,
                                              optional_temp=self.optional)
        return reports["comparison.json"]

    def test_source_row_marks_embedded_optional_and_preserves_same_name_science(self):
        self.write_inputs("NEP-4", optional_dec=80)
        report = self.evaluate()
        self.assertEqual(report["unplaced"], [])
        self.assertEqual([p["kind"] for p in report["baseline"]["periods"]], ["EX", "WF"])
        self.assertEqual(report["baseline"]["exposures_by_kind_and_band"],
                         {"EX": {"u": 1}, "temp": {"u": 1}, "WF": {"u": 1}})
        self.assertEqual(report["trial"]["exposures_by_kind_and_band"],
                         {"EX": {"u": 1}, "temp": {"u": 2}, "WF": {"u": 1}})
        self.assertCountEqual([(v["target_id"], v["object_name"], v["origin"]) for v in report["trial"]["temp"]],
                              [("EP", "EP", "independent"), ("WF2250sci", self.optional_name, "project_optional")])
        change, = report["matched_temp_changes"]
        self.assertEqual(change["object_name"], self.optional_name)
        self.assertGreater(change["start_shift_seconds"], 0)

    def test_shifted_optional_uses_its_temp_altitude_limit_inside_a_wf_period(self):
        # At the original close the field is 35 degrees up, moving toward the western horizon.
        # The pinned 45-second EP shifts it past the temp limit while both WF pointings fit.
        site = earth_location(telescope_site(self.profile))

        def horizon(seconds):
            return AltAz(location=site, obstime=Time(self.start + timedelta(seconds=seconds)), pressure=0 * u.hPa)

        with iers.conf.set_temp("auto_download", False), iers.conf.set_temp("auto_max_age", None):
            source = SkyCoord(az=270 * u.deg, alt=35 * u.deg, frame=horizon(55)).icrs
            lower = (35 + source.transform_to(horizon(90)).alt.deg) / 2
        self.write_inputs("WF100sci-1", optional_dec=source.dec.deg, optional_ra=source.ra.deg)
        report = self.evaluate({"temp": {"min_altitude_deg": lower}, "WF": {"min_altitude_deg": 0}})
        missing, = report["unplaced"]
        self.assertEqual(missing["target_id"], "EP")
        self.assertIn("shifted science visibility", missing["reason"])
        self.assertEqual(report["baseline"]["temp"], report["trial"]["temp"])
        self.assertEqual(report["trial"]["exposures_by_kind_and_band"], {"WF": {"u": 2}, "temp": {"u": 1}})
