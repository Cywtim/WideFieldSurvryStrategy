from datetime import datetime, timedelta, timezone
import unittest
from unittest.mock import patch

from wfst_strategy.period_temp import schedule, science_reservations


ORIGIN = datetime(2026, 12, 3, 19, tzinfo=timezone.utc)
def at(seconds):
    return ORIGIN + timedelta(seconds=seconds)


BASE = {"instrument": dict(slew_seconds=0, filter_change_seconds=30, readout_seconds=0,
                           min_altitude_deg=-90, max_sun_altitude_deg=90, min_moon_separation_deg=0)}


def row(stamp, band='r', seconds=20, ra=5, **extra):
    return dict(start=at(stamp), band=band, seconds=seconds, ra_deg=ra, dec_deg=75, **extra)


def period(name, rows):
    return dict(id=name, kind=name, rows=rows)


def req(key='EP', bands=('r',), seconds=20, **extra):
    return dict(target_id=key, ra_deg=10, dec_deg=75, bands=list(bands), exposure_seconds=seconds, **extra)


class BoundaryPlannerTests(unittest.TestCase):
    def test_full_science_night_proposes_only_a_boundary_budget(self):
        inputs = [period("DH", [row(0, original_start=at(0))]),
                  period("WF", [row(20, original_start=at(20))])]
        request = req(window_start=at(20), window_end=at(40))
        self.assertTrue(schedule(inputs, [request], BASE, at(0), at(40))["unplaced"])
        self.assertEqual(science_reservations(inputs, [request], BASE, at(0), at(40), {}), {1: 20})
        self.assertEqual(inputs[1]["rows"][0]["start"], at(20))

    def test_available_band_seams_and_released_gap(self):
        scaffold = [period('DH1', [row(0, 'u')]),
                    period('DH2', [row(25, 'u'), row(80, 'r')]),
                    period('WF', [row(130, 'r', released_before=True), row(225, 'r', released_before=True)])]
        request = req(bands=('r', 'u'), window_start=at(20))
        result = schedule(scaffold, [request], BASE, at(0), at(248), instrument={'temp_overhead_seconds': 10})
        self.assertFalse(result['unplaced'])
        self.assertEqual([(p['boundary'], p['bands']) for p in result['placements']], [(1, ['u']), (2,['r'])])
        science = [p for p in result['periods'] if p['kind'] != 'temp']
        self.assertGreater(science[1]['rows'][0]['start'], at(25))
        self.assertEqual(science[-1]['rows'][-1]['end'], at(245))
        self.assertEqual(scaffold[1]['rows'][0]['start'], at(25))

    def test_lower_priority_earlier_deadline_can_precede_committed_temp(self):
        requests = [req('late', priority=20, window_start=at(90), window_end=at(130)),
                    req('early', priority=1, window_start=at(0), window_end=at(30))]
        result = schedule([], requests, BASE, at(0), at(140))
        self.assertFalse(result['unplaced'])
        self.assertEqual([p['target_id'] for p in result['periods']], ['early','late'])
        self.assertEqual(sum(p['added_setup_seconds'] for p in result['placements']), 0)

    def test_order_and_interband_gap_are_hard_constraints(self):
        request = req(bands=('r','u'), ordered=True, allow_split=False, max_gap_seconds=10)
        result = schedule([], [request], BASE, at(0), at(300))
        self.assertTrue(result['unplaced'])
        self.assertEqual(result['placements'], [])
        request['max_gap_seconds'] = 40
        result = schedule([], [request], BASE, at(0), at(300))
        self.assertEqual(result['placements'][0]['bands'], ['r','u'])

    def test_shifted_science_visibility_is_checked_before_acceptance(self):
        fixed = period('DH', [row(10)])
        request = req(window_end=at(22))
        with patch('wfst_strategy.period_temp._visible_science', side_effect=lambda changed,*a: not changed):
            result = schedule([fixed], [request], BASE, at(0), at(80))
        self.assertTrue(result['unplaced'])
        self.assertEqual(result['periods'][0]['rows'][0]['start'], at(10))

    def test_unrelated_temp_scaffold_and_invisible_requests(self):
        untouched = period('temp', [row(20)])
        r = req(min_altitude_deg=89.5)
        result = schedule([untouched], [r], BASE, at(0), at(200))
        self.assertTrue(result['unplaced'])
        self.assertEqual(result['periods'][0]['rows'][0]['end'], at(40))

    def test_angular_slew_and_altitude_score_choose_the_boundary(self):
        scaffold = [period('WF', [row(0, ra=9)]), period('DH', [row(100, ra=11)]),
                    period('WF2', [row(170, ra=170)])]
        result = schedule(scaffold, [req(window_start=at(20))], BASE, at(0), at(240))
        self.assertEqual(result['placements'][0]['boundary'], 1)
        self.assertLess(result['placements'][0]['extra_slew_deg'], .05)

    def test_multiple_same_boundary_have_marginal_costs_and_no_duplicate_filters(self):
        requests = [req('A', bands=('u',), priority=2), req('B', bands=('g',), priority=1)]
        result = schedule([], requests, BASE, at(0), at(200))
        self.assertFalse(result['unplaced'])
        self.assertEqual(sum(p['extra_filter_changes'] for p in result['placements']), 1)
        self.assertEqual(sum(p['added_setup_seconds'] for p in result['placements']), 30)

    def test_auto_candidates_report_commanded_geometry_and_can_be_reselected(self):
        start = row(0, ra=55, target_id="WF-first")
        end = row(30, ra=359, target_id="WF-last")
        following = row(120, ra=1, target_id="DH-first")
        far = row(260, ra=85, target_id="DH-last")
        inputs = [period("WF", [start, end]), period("DH", [following, far])]
        target = dict(req(window_start=at(50)), ra_deg=0)

        automatic = schedule(inputs, [target], BASE, at(0), at(500))
        explicit = schedule(inputs, [dict(target, placement="auto")], BASE, at(0), at(500))
        self.assertEqual(automatic, explicit)
        paths = automatic["diagnostics"][0]["candidates"]
        self.assertEqual(paths[0]["boundary_by_band"], {"r": 1})
        visit = paths[0]["visits"][0]
        self.assertEqual(visit["after_science_period"]["id"], "WF")
        self.assertEqual(visit["before_science_period"]["id"], "DH")
        self.assertEqual(visit["previous_pointing"]["target_id"], "WF-last")
        self.assertEqual(visit["next_pointing"]["target_id"], "DH-first")
        self.assertLess(visit["incoming_deg"], .3)
        self.assertAlmostEqual(visit["detour_deg"], visit["incoming_deg"] + visit["outgoing_deg"] - visit["direct_deg"])
        self.assertIn(visit["altitude_trend"], {"rising", "setting", "level"})
        self.assertGreater(len(paths), 1)
        other = paths[1]
        chosen = dict(target, boundary_by_band=other["boundary_by_band"])
        replay = schedule(inputs, [chosen], BASE, at(0), at(500))
        self.assertFalse(replay["unplaced"])
        actual = replay["diagnostics"][0]["candidates"][0]
        self.assertEqual(actual["boundary_by_band"], other["boundary_by_band"])
        self.assertEqual(actual["visits"], other["visits"])
        self.assertEqual(replay["placements"][0]["boundary"], other["boundary_by_band"]["r"])

    def test_agent_can_review_a_shorter_detour_with_more_filter_changes(self):
        fields = [(85, "r"), (130, "r"), (190, "r"), (240, "r"), (290, "r"), (350, "g"), (10, "g"), (85, "r")]
        inputs = [period(str(i), [dict(row(100 + i*200, band, ra=ra), dec_deg=0)])
                  for i, (ra, band) in enumerate(fields)]
        target = dict(req(), ra_deg=0, dec_deg=0)
        result = schedule(inputs, [target], BASE, at(0), at(1800))
        options = result["diagnostics"][0]["candidates"]
        self.assertEqual(len(options), 3)
        shortest = next(v for v in options if v["geometry_preferred"])
        self.assertNotEqual(shortest["boundary_by_band"], options[0]["boundary_by_band"])
        self.assertEqual(shortest["boundary_by_band"], {"r": 6})
        self.assertAlmostEqual(shortest["extra_slew_deg"], 0)
        self.assertEqual(shortest["extra_filter_changes"], 2)
        self.assertEqual(options[0]["extra_filter_changes"], 0)

    def test_boundary_selection_is_checked_during_search_and_reservation(self):
        inputs = [period("DH", [row(0, original_start=at(0))]),
                  period("WF", [row(20, original_start=at(20))])]
        target = req(window_start=at(20), window_end=at(40), boundary_by_band={"r": 1})
        diag = []
        self.assertTrue(schedule(inputs, [target], BASE, at(0), at(40))["unplaced"])
        self.assertEqual(science_reservations(inputs, [target], BASE, at(0), at(40), {}, diagnostics=diag), {1: 20})
        self.assertEqual(diag[0]["candidates"][0]["boundary_by_band"], {"r": 1})
        for invalid in ({"g": 1}, {"r": -1}, {"r": 3}, {"r": True}, {"r": "1"}):
            with self.subTest(invalid=invalid), self.assertRaisesRegex(ValueError, "boundary_by_band"):
                schedule(inputs, [dict(target, boundary_by_band=invalid)], BASE, at(0), at(40))
        with self.assertRaisesRegex(ValueError, "placement"):
            schedule(inputs, [dict(target, placement="after")], BASE, at(0), at(40))
        pins = {"u": 1, "r": 0}
        impossible = req(bands=("u", "r"), seconds=5, ordered=True, boundary_by_band=pins)
        self.assertTrue(schedule(inputs, [impossible], BASE, at(0), at(400))["unplaced"])
        together = dict(impossible, ordered=False, allow_split=False)
        self.assertTrue(schedule(inputs, [together], BASE, at(0), at(400))["unplaced"])

    def test_compacts_only_the_suffix_after_a_released_temp(self):
        science = period('WF', [row(0), row(130, released_before=True, released_start=at(70)), row(155)])
        # The final request must follow the indicated visibility window start.
        # Its own shutter plus the 30 s handoff would overrun the fixed end
        # if the baseline science suffix kept its former absolute timestamps.
        request = req(window_start=at(165), window_end=at(200), seconds=30)
        result = schedule([science], [request], BASE, at(0), at(200),
                          instrument={'slew_seconds': 30})
        self.assertFalse(result['unplaced'])
        self.assertEqual(result['placements'][0]['boundary'], 1)
        self.assertEqual([r['start'] for r in result['periods'][0]['rows']], [at(0), at(70), at(95)])

    def test_existing_temp_deadline_is_preserved(self):
        fixed = period('temp', [row(10)])
        request = req(window_start=at(0), window_end=at(21), seconds=20)
        result = schedule([fixed], [request], BASE, at(0), at(120))
        self.assertTrue(result['unplaced'])
        self.assertEqual(result['periods'][0]['rows'][0]['start'], at(10))
