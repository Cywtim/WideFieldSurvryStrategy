import unittest
import numpy as np
from wfst_strategy.dither_model import Camera, coverage, metrics, focal_offsets_arcsec
from wfst_strategy.dither_optimize import optimize
from wfst_strategy.dither import legacy_phase, legacy_ra_position, commanded_position

class DitherDesignTests(unittest.TestCase):
    def test_translations_histogram_and_no_shared_state(self):
        tile=np.array([[1,0],[0,0]])
        before=tile.copy()
        depth=coverage(tile,[[0,0],[.5,0],[0,.5],[.5,.5]])
        np.testing.assert_array_equal(depth,np.ones((2,2)))
        np.testing.assert_array_equal(tile,before)
        np.testing.assert_array_equal(coverage(tile,[[0,0]]),tile)
        self.assertEqual(metrics(depth)['at_least_target_fraction'],1)
        self.assertEqual(metrics(depth)['histogram'],{'1':4})

    def test_period_wrap_and_count_not_boolean(self):
        tile=np.array([[2,0],[0,1]])
        np.testing.assert_array_equal(coverage(tile,[[-.5,0]]),coverage(tile,[[.5,0]]))
        self.assertEqual(coverage(tile,[[0,0]]*200)[0,0],400)

    def test_geometric_tiling(self):
        cam=Camera(((-.5,-.5,1,1),),(1,1),1,1)
        np.testing.assert_array_equal(cam.raster((8,8)),np.ones((8,8)))
        w=Camera.wfst();a=w.raster((64,64));b=w.raster((64,64))
        np.testing.assert_array_equal(a,b)
        self.assertTrue((a==0).any());self.assertTrue((a>0).any())

    def test_rotation_units_and_command_bridge(self):
        cam=Camera(((-.5,-.5,1,1),),(2,4),4,2)
        sky=focal_offsets_arcsec([[.5,0]],cam,90)
        np.testing.assert_allclose(sky,[[0,.5]],atol=1e-12)
        target=dict(ra_deg=359.99,dec_deg=60,dither_east_arcsec=sky[0,0],dither_north_arcsec=sky[0,1])
        self.assertAlmostEqual(commanded_position(target).dec.deg,60+.5/3600,places=8)

    def test_search_reproducible_and_no_worse(self):
        tile=np.array([[1,0],[0,0]])
        base=[[0,0]]*4
        a,r=optimize(tile,base,iterations=200,seed=3)
        b,s=optimize(tile,base,iterations=200,seed=3)
        np.testing.assert_array_equal(a,b);self.assertEqual(r,s)
        self.assertEqual(r['candidate']['uncovered_fraction'],0)
        np.testing.assert_array_equal(a[0],[0,0])
        self.assertFalse(r['global_optimum_proven'])

    def test_native_geometry_matches_original_coordinates(self):
        from types import SimpleNamespace
        import pandas as pd
        import astropy.units as u
        from astropy.coordinates import SkyCoord, EarthLocation
        from astropy.utils import iers
        from wfst_strategy.native_wfst.geometry import Geometry
        iers.conf.auto_download = False
        geometry = Geometry(SimpleNamespace(location=EarthLocation.from_geodetic(93.8972*u.deg,38.60638*u.deg,4163*u.m)))
        geometry.find_ra_width = lambda ra, dec: np.array([.06])
        original = pd.DataFrame({'0':['WF1sci','WF2sci'], '1':[2461383.1,2461383.2],
                                 '2':['23:59:00','01:00:00'], '3':['+47:00:00','-10:00:00'],
                                 '6':[0.,0.], '7':['d','no_d']})
        out = geometry.sci_dither_new(original.copy())
        old = SkyCoord('23h59m00s','+47d00m00s')
        expected = SkyCoord(ra=(old.ra.rad+.06*1/3*(1+.02))*u.rad,dec=old.dec)
        self.assertEqual(out.loc[0,'2'],expected.to_string('hmsdms').split()[0])
        self.assertEqual(out.loc[0,'3'],expected.to_string('hmsdms').split()[1])
        self.assertEqual(out['0'].tolist(),['WF1sci-2','WF2sci-1'])
        self.assertEqual(out.loc[1,'2'],'01h00m00s')

    def test_audit_uses_final_wf_rows_and_rejects_mismatch(self):
        import csv
        import json
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from wfst_strategy.dither_cli import audit_night
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            def write(name, header, rows):
                with (root/name).open('w',newline='') as f:
                    w=csv.writer(f);w.writerow(header);w.writerows(rows)
            (root/'project.json').write_text(json.dumps({'programs':{'WF':{'grid':'wide'}},'grids':{'wide':{'catalog':'fields.csv'}}}))
            write('fields.csv',['field_id','ra_deg','dec_deg'],[['1',15,20]])
            header=[str(i) for i in range(7)]
            wf=['WF1sci-1',2461383.1,'01h00m00s','+20d00m00s','u',30,45]
            temp=['WF1sci-1',2461383.2,'01h00m00s','+20d00m00s','u',30,45]
            write('night.csv',header,[wf,temp]);write('wf.csv',header,[wf])
            write('index.csv',['kind','filename','period','exposures','merged_first_data_row','merged_last_data_row'],
                  [['WF','wf.csv',0,1,1,1],['temp','temp.csv',1,1,2,2]])
            rows=audit_night(root/'night.csv',root/'project.json')
            self.assertEqual(len(rows),1)
            self.assertAlmostEqual(rows[0]['separation_arcsec'],0,places=6)
            wf[2]='02h00m00s';write('night.csv',header,[wf,temp])
            with self.assertRaisesRegex(ValueError,'Merged WF'):
                audit_night(root/'night.csv',root/'project.json')

    def test_invalid_inputs(self):
        for tile in [np.array([1,2]),np.array([[1,-1],[0,0]]),np.array([[1,np.nan],[0,0]])]:
            with self.assertRaises(ValueError):coverage(tile,[[0,0]])
        with self.assertRaises(ValueError):coverage(np.ones((2,2)),[[np.inf,0]])
        with self.assertRaises(ValueError):Camera.wfst().raster((1,2))
        with self.assertRaises(ValueError):metrics(np.ones((2,2)),0)
        with self.assertRaises(ValueError):optimize(np.ones((2,2)),[[0,0],[2,0]])

    def test_legacy_convention_and_ra_wrap(self):
        for value,expected in [(0,'d'),(.9,'d'),(1,'no_d'),(1.9,'no_d'),(2,'d')]:
            self.assertEqual(legacy_phase(value),expected)
        x=legacy_ra_position(2*np.pi-.01,.5,.1,'d')
        self.assertAlmostEqual(x.ra.rad,.024)
        self.assertAlmostEqual(x.dec.rad,.5)
        with self.assertRaises(ValueError):legacy_phase(float('nan'))

if __name__=='__main__':unittest.main()
