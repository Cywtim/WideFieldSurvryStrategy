import math
import unittest
from types import SimpleNamespace
import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.utils import iers
from wfst_strategy.dither_policy import normalize_wf_dither, wf_dither_policies, shifted_radians
from wfst_strategy.dither import legacy_phase
from wfst_strategy.native_wfst.geometry import Geometry

iers.conf.auto_download = False

class ConfiguredDitherTests(unittest.TestCase):
    def test_default_formula_identical(self):
        for ra in [0., 1., 6.28]:
            for dec in [-.2, .8]:
                a,b=shifted_radians(ra,dec,.06)
                self.assertEqual(a,ra+.06*1/3*(1+.02))
                self.assertEqual(b,dec)

    def test_coordinate_fractions_and_pole_rejection(self):
        a,b=shifted_radians(1.,.5,.06,dict(ra_fraction=-.2,dec_fraction=.1))
        self.assertAlmostEqual(a,1.-.012)
        self.assertAlmostEqual(b,.5+math.radians(.26))
        with self.assertRaises(ValueError):
            shifted_radians(0,math.radians(89.9),.1,dict(dec_fraction=1))
        for value in [dict(ra_fraction=True),dict(dec_fraction=float('nan')),dict(dec_height_deg=0),dict(typo=1)]:
            with self.assertRaises(ValueError):normalize_wf_dither(value)

    def test_history_deduplicated_and_legacy_retained(self):
        policies=wf_dither_policies(dict(wf_dither=dict(ra_fraction=.2,dec_fraction=.1),
                                      wf_dither_history=[dict(ra_fraction=.1),dict(ra_fraction=.34)]))
        self.assertEqual(len(policies),3)
        self.assertEqual(policies[0],normalize_wf_dither())

    def test_native_even_odd_and_non_wf(self):
        geometry=Geometry(SimpleNamespace(location=EarthLocation.from_geodetic(93.8972*u.deg,38.60638*u.deg,4163*u.m)))
        geometry.find_ra_width=lambda ra,dec:np.array([.06])
        geometry.wf_dither=normalize_wf_dither(dict(ra_fraction=.2,dec_fraction=.1))
        frame=pd.DataFrame({'0':['WF1sci','WF2sci','DHugr3sci'],
            '1':[2461383.1,2461383.2,2461383.3], '2':['01:00:00']*3,'3':['+20:00:00']*3,
            '6':[0.]*3,'7':[legacy_phase(2),legacy_phase(3),'d']})
        out=geometry.sci_dither_new(frame)
        positions=[SkyCoord(row['2'],row['3'],unit=(u.hourangle,u.deg)) for _,row in out.iterrows()]
        self.assertAlmostEqual(positions[0].ra.deg,15+math.degrees(.06*.2),places=5)
        self.assertAlmostEqual(positions[0].dec.deg,20.26,places=5)
        self.assertAlmostEqual(positions[1].ra.deg,15,places=5)
        self.assertAlmostEqual(positions[1].dec.deg,20,places=5)
        self.assertAlmostEqual(positions[2].dec.deg,20,places=5)
        self.assertEqual(out['0'].tolist(),['WF1sci-2','WF2sci-1','DHugr3sci'])
