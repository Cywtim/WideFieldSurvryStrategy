"""Regression checks for revisiting a filter after monthly credits change."""
from datetime import date, timedelta
from types import SimpleNamespace
import unittest
from astropy.time import Time, TimeDelta
from wfst_strategy.native_wfst.sequence import SequenceWriter
from wfst_strategy.native_wfst.wf_cadence import PointingCadence

class PairRetryTests(unittest.TestCase):
    def writer(self):
        night = date(2026, 12, 7)
        balance = dict(bands=list('ugr'), window_nights=30,
                       same_night_pair_bands=['u','g'], selected_bands=['u','g'])
        cadence = PointingCadence([4,7], night, {}, {}, range(400), balance=balance)
        cadence.enable_monthly_guard(dict(
            accepted_field_nights_by_band=dict(u=1472,g=2099,r=2194),
            previous_window=dict(accepted_field_nights_by_band=dict(u=1654,g=2166,r=2194))))
        writer = SequenceWriter(SimpleNamespace(groups={0:list(range(400))}), None, cadence)
        now = Time('2026-12-07T22:00:00')
        writer._pair_retry = dict(band='g', groups=[0], end=now+TimeDelta(300+20+20*47+1,format='sec'),
                                 overhead=20,stopped=False)
        return writer, now

    def test_monthly_repair_releases_retry_without_exceeding_cap(self):
        w, now = self.writer()
        w.wf_cadence.committed={(f,'g') for f in range(95)}
        w._monthly_provisional={(f,'u') for f in range(150)}
        self.assertFalse(w._pair_retry_ready(now,30))
        w._monthly_provisional={(f,'u') for f in range(210)}
        self.assertTrue(w._pair_retry_ready(now,30))
        visits=w._monthly_provisional.copy()
        for f in range(95,123):
            self.assertTrue(w.wf_cadence.monthly_visit_allowed(f,'g',visits))
            visits.add((f,'g'))
        self.assertFalse(w.wf_cadence.monthly_visit_allowed(123,'g',visits))

    def test_retry_requires_same_night_partner_and_respects_cooldown(self):
        w, now=self.writer()
        w.wf_cadence.accepted[(1,'g')]=date(2026,12,6)
        w.wf_cadence.committed={(2,'g'),(3,'u')}
        self.assertEqual(w._pair_retry_fields('g',[0],{(1,'u'),(2,'u'),(4,'u')}),{3,4})

    def test_no_filter_change_when_remaining_time_cannot_fit_exposure(self):
        w, now=self.writer()
        w._monthly_provisional={(f,'u') for f in range(239)}
        w._pair_retry['end']=now+TimeDelta(300+20+29,format='sec')
        self.assertFalse(w._pair_retry_ready(now,30))

    def test_finished_pass_credits_are_revalidated_before_retry(self):
        w, now=self.writer()
        w.wf_cadence.committed={(f,'g') for f in range(95)}
        # Optimistic planned u rows have been dropped by the commanded-position check.
        w._monthly_provisional={(f,'u') for f in range(239)}
        w._retained_pass_visits=lambda rows, period: {(f,'u') for f in range(150)}
        w._science_tiles=lambda *a,**kw: self.fail('Monthly-invalid retry was emitted')
        rows,end=w._retry_pairs([],now,now+TimeDelta(1000,format='sec'),0,[0],'g',
                               [[None,None],[None,None]],[[None,None],[None,None]],
                               'sci',30,'d','unused',20)
        self.assertEqual(rows,[])
        self.assertEqual(end,now)
