"""End-to-end rules for a single-night draft, including real sky visibility."""
import unittest
from datetime import datetime, timedelta, timezone

from wfst_strategy.planner import plan


class DraftTest(unittest.TestCase):
    def setUp(self):
        self.start = datetime(2026, 12, 8, 13, tzinfo=timezone.utc)
        self.end = self.start + timedelta(minutes=10)
        self.profile = {
            "project": "unit", "revision": "v1", "timezone": "Asia/Shanghai",
            "site": {"longitude_deg": 93.8972, "latitude_deg": 38.60638, "elevation_m": 4163},
            "instrument": {"readout_seconds": 5, "filter_change_seconds": 10,
                           "slew_seconds": 10, "min_altitude_deg": 30,
                           "max_sun_altitude_deg": -18, "min_moon_separation_deg": 25},
            "programs": {"pilot": {"kind": "example", "visit_rule": "any", "bands": ["i"],
                                   "exposures_per_band": 1, "exposure_seconds": 30,
                                   "priority": 1, "cadence_nights": [7, 7],
                                   "freshness_nights": None}},
        }
        self.targets = [{"program": "pilot", "target_id": key, "ra_deg": ra, "dec_deg": 30}
                        for key, ra in (("A", 45), ("B", 225))]
        self.history = {
            "project": "unit", "revision": "v1", "as_of": "2026-12-07",
            "rows": [{"program": "pilot", "target_id": t["target_id"],
                      "last_visit": "2026-12-01", "due_from": "2026-12-08",
                      "due_by": "2026-12-08", "bands": {"i": {"last_good": "2026-12-01"}}}
                     for t in self.targets],
        }

    def draft(self):
        return plan(self.profile, self.targets, self.history, self.start, self.end)

    def test_dither_window_and_hidden_field(self):
        target = self.targets[0]
        target["window_start"] = (self.start + timedelta(minutes=3)).isoformat()
        target["dither_east_arcsec"] = 60
        draft = self.draft()
        exposure, = draft["exposures"]
        self.assertEqual((exposure["target_id"], exposure["band"]), ("A", "i"))
        self.assertEqual(datetime.fromisoformat(exposure["start_utc"]),
                         self.start + timedelta(minutes=3, seconds=20))
        self.assertGreater(exposure["commanded_ra_deg"], exposure["ra_deg"])
        self.assertEqual(draft["deferred"][0]["target_id"], "B")

    def test_sequence_is_atomic_and_windows_expire(self):
        self.profile["programs"]["pilot"]["visit_rule"] = "sequence"
        self.targets[0]["recipe"] = {"bands": ["i", "z"], "exposure_seconds": 180,
                                     "exposures_per_band": 2}
        self.targets[1]["window_end"] = self.start.isoformat()
        self.assertEqual(self.draft()["exposures"], [])
        self.end += timedelta(minutes=5)
        rows = self.draft()["exposures"]
        self.assertEqual([e["band"] for e in rows], ["i", "i", "z", "z"])
        for first, second in zip(rows, rows[1:]):
            self.assertLess(first["end_utc"], second["start_utc"])

    def test_freshness_at_next_revisit(self):
        self.profile["programs"]["pilot"].update(bands=["u", "g", "r"],
                                                cadence_nights=[3, 4], freshness_nights=4)
        for row in self.history["rows"]:
            row.update(last_visit="2026-12-05", due_from="2026-12-08", due_by="2026-12-09",
                       bands={b: {"last_good": "2026-12-05"} for b in ("u", "g", "r")})
        self.assertEqual([e["band"] for e in self.draft()["exposures"]], ["u", "g", "r"])

    def test_completed_one_off_and_moon_limit(self):
        self.profile["programs"]["pilot"]["cadence_nights"] = None
        self.assertEqual(self.draft()["exposures"], [])
        self.history["rows"][0].update(last_visit=None, due_from=None, due_by=None)
        self.profile["instrument"]["min_moon_separation_deg"] = 180
        self.assertEqual(self.draft()["exposures"], [])

    def test_competing_due_targets_each_receive_a_visit(self):
        self.targets[1]["ra_deg"] = 46
        self.end = self.start + timedelta(seconds=100)
        self.profile["programs"]["pilot"].update(bands=["g", "r"], freshness_nights=4)
        rows = self.draft()["exposures"]
        self.assertEqual([(r["target_id"], r["band"]) for r in rows], [("A", "g"), ("B", "g")])

    def test_unavailable_band_defers_sequence_and_allows_other_wide_bands(self):
        wide = self.profile["programs"]["pilot"]
        wide.update(bands=["u", "g", "r"], freshness_nights=4)
        self.profile["programs"]["deep"] = {**wide, "visit_rule": "sequence"}
        self.targets[1].update(program="deep", ra_deg=46)
        self.history["rows"][1]["program"] = "deep"
        draft = plan(self.profile, self.targets, self.history, self.start, self.end, ["g", "r"])
        self.assertEqual(draft["available_bands"], ["g", "r"])
        self.assertEqual([(e["program"], e["band"]) for e in draft["exposures"]],
                         [("pilot", "g"), ("pilot", "r")])
        self.assertEqual({(d["program"], tuple(d["bands"])) for d in draft["deferred"]},
                         {("deep", ("u",)), ("pilot", ("u",))})

    def test_light_time_and_stale_history(self):
        self.profile["instrument"]["max_sun_altitude_deg"] = -90
        self.assertEqual(self.draft()["exposures"], [])
        self.history["as_of"] = "2026-12-08"
        with self.assertRaisesRegex(ValueError, "preceding"):
            self.draft()


if __name__ == "__main__":
    unittest.main()
