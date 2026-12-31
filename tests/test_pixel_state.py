import json
from importlib.util import find_spec
import unittest

import numpy as np
from os_physics import port_history as ph, port_cameras


class Pixels(unittest.TestCase):
    def test_counts(self):
        det = dict(pixel_pitch_mm=[1,1],gain_e_per_adu=1,bit_depth=8,
                   full_well_e=2,read_noise_e=0)
        _,valid,n = ph._sample(dict(signal_e=[[1]],dark_e_per_pixel=0),det,
                               np.random.default_rng(4),100000,10)
        # Only one electron is usable. P(N=0)=P(N=1)=exp(-1).
        self.assertAlmostEqual(valid.mean(),np.exp(-1),delta=.005)
        self.assertAlmostEqual(n/100000,1-2*np.exp(-1),delta=.005)

    @unittest.skipUnless(find_spec("os_optics"),"optional engine")
    def test_tilt(self):
        plane = dict(ex=[[[1,0]]*8]*6,ey=[[[0,0]]*8]*6,
                     dx_nm=200,dy_nm=200,n=1.,wavelength_nm=500.)
        detector = dict(pixel_pitch_mm=[.0002]*2,pixel_count=[4,4],fill_factor=1.)
        row = port_cameras.capture(dict(plane=plane,origin_nm=[0,0]),1,1,
            distance_m=1e-5,padding=1,detector=detector,rotation_rad=[.08,0,0])
        self.assertAlmostEqual(row["plane_W"]/row["emitted_W"],np.cos(.08),12)

    @unittest.skipUnless(find_spec("os_optics") and find_spec("os_photonics"),"optional engines")
    def test_resume(self):
        from benchmarks.port_cameras import build
        job = build(4)
        job["case"]["steps"] = [dict(dt_s=.01,power_factor=f) for f in (.5,0.,.5)]
        for k in ("reflected","transmitted"):
            job[k].update(tau_s=.004,rotation_rad=[.01,0,0])
            job[k]["detector"]["full_well_e"] = 1e15
        job.update(windows_s=[[0,.015],[.015,.03]],finite_axes=True,
                   trials=dict(count=5,seed=3,bias_adu=20),
                   calibration_rad_m=[[-1e6,0,1e6,0],[0,1e6,0,1e6]])
        full = ph.solve(**job)
        first = ph.solve(**job,budget=full["thermal"]["steps"][0]["iterations"])
        saved = json.loads(json.dumps(first["checkpoint"]))
        self.assertEqual(saved["state"]["time_s"],.01)
        final = ph.solve(**job,budget=100,checkpoint=saved)
        self.assertEqual(full["cameras"],final["cameras"])
        self.assertEqual(full["drift"],final["drift"])
        self.assertEqual(final["drift"][0]["trials"]["usable"],0)
        saved["state"]["time_s"] = 0
        with self.assertRaisesRegex(ValueError,"checkpoint"):
            ph.solve(**job,budget=100,checkpoint=saved)
