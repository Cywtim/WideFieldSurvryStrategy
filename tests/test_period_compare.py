from datetime import datetime, timedelta, timezone
import json
import unittest

try:
    from wfst_strategy.period_compare import compare
except ImportError:
    compare = None


@unittest.skipUnless(compare, "period comparisons require astropy")
class PeriodComparisonTests(unittest.TestCase):
    def test_recovered_science_and_independent_temp(self):
        base = datetime(2026, 12, 3, 15, 50, tzinfo=timezone.utc)
        def row(src, name, offset, ra, band):
            return dict(source_row=src, target_id=name, start=base + timedelta(seconds=offset),
                        band=band, seconds=30., ra_deg=ra, dec_deg=0.)

        a, e, b = row(1, "a", 0, 0, "u"), row(2, "ep", 400, 1, "r"), row(3, "b", 550, 2, "r")
        original = [dict(kind="WF", id=0, rows=[a, e]), dict(kind="DH", id=1, rows=[b])]
        new = [dict(kind="WF", id=0, rows=[a]), dict(kind="DH", id=1, rows=[dict(b, start=b["start"] + timedelta(seconds=20))]),
               dict(kind="temp", id="temp-1", rows=[row(None, "ep", 650, 1, "r")])]
        loaded = dict(original_periods=original, removed=[e])
        report = compare(loaded, dict(periods=new), dict(timezone="Asia/Shanghai"),
                         base, base + timedelta(hours=1), dict(filter_change_seconds=300))
        json.dumps(report)
        self.assertEqual(report["retained_science"]["expected"], 2)
        self.assertTrue(report["retained_science"]["same_order_and_count"])
        self.assertEqual(report["retained_science"]["changed_command_source_rows"], [])
        self.assertEqual(report["retained_science"]["per_period"][1]["last_shift_seconds"], 20)
        self.assertEqual(report["baseline"]["exposures_by_kind_and_band"]["temp"], {"r": 1})
        self.assertEqual(report["trial"]["temp"][0]["period"], "temp-1")
        self.assertEqual(report["trial"]["last_close_local"], "2026-12-04T00:01:20.000+08:00")
        self.assertEqual(report["trial"]["minimum_changed_filter_gap_seconds"], 540)
        self.assertEqual(report["trial_minus_baseline"]["summed_pointing_separation_deg"], 1)
        self.assertEqual(report["trial_minus_baseline"]["last_close_seconds"], 100)
        self.assertEqual(report["trial"]["short_filter_changes"], 0)
        self.assertEqual(report["trial"]["overlapping_exposures"], 0)

        edited = [dict(kind="WF", id=0, rows=[dict(b, band="u"), dict(b, band="r")])]
        bad = compare(loaded, dict(periods=edited), dict(timezone="UTC"), base,
                      base + timedelta(minutes=5), dict(filter_change_seconds=300))
        checks = bad["retained_science"]
        self.assertFalse(checks["same_order_and_count"])
        self.assertEqual(checks["missing_source_rows"], [1])
        self.assertEqual(checks["extra_source_rows"], [3])
        self.assertEqual(bad["trial"]["overlapping_exposures"], 1)
        self.assertEqual(bad["trial"]["short_filter_changes"], 1)
        self.assertEqual(bad["trial"]["outside_allocation"], 2)
