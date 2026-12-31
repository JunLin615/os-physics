import json
import unittest
from importlib.util import find_spec
import numpy as np
from os_physics import port_history as ph


class History(unittest.TestCase):
    def test_lag(self):
        for t in (1e-10, .1, 3., 100.):
            total,end = ph._lag(7.,0.,t,1.)
            self.assertAlmostEqual(end,7*(1-np.exp(-t)))
            self.assertAlmostEqual(total+end,7*t)
            self.assertGreater(total,0.)
        self.assertAlmostEqual(ph._lag(7.,0.,1e-10,1.)[0]/3.5e-20,1.,9)

    def test_noise(self):
        det = dict(pixel_pitch_mm=[1.,2.],dark_current_e_per_s=1,read_noise_e=2,full_well_e=100)
        row = ph._read(np.array([[10.,10.]]),det,1.)
        self.assertAlmostEqual(row["covariance_m2"][0][0],30*(.0005/20)**2,17)
        self.assertEqual(ph._read(np.array([[99.]]),det,1.)["status"],"saturated")

    @unittest.skipUnless(find_spec("os_optics") and find_spec("os_photonics"),"optional engines")
    def test_afterglow(self):
        from benchmarks.port_cameras import build
        job = build(4)
        job["case"]["steps"] = [dict(dt_s=.01,power_factor=f) for f in (.5,0)]
        for k in ("reflected","transmitted"):
            job[k]["tau_s"] = .01
            job[k]["detector"]["full_well_e"] = 1e15
        r = ph.solve(**job,windows_s=[[0,.01],[.01,.02]],
                     calibration_rad_m=[[-1,0,1,0],[0,1,0,1]])
        json.dumps(r,allow_nan=False)
        for cam in r["cameras"].values():
            a,b = cam["exposures"]
            self.assertAlmostEqual(b["total_e"]/a["total_e"],np.e*(1-1/np.e)**2)
        np.testing.assert_allclose(r["drift"][1]["drift_rad"],0,atol=1e-20)
