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


class Motion(unittest.TestCase):
    def test_integral(self):
        from unittest.mock import patch

        spec = dict(motion_step_s=.02,distance_m=1.,padding=1,
                    detector=dict(full_well_e=.3,read_noise_e=0,dark_current_e_per_s=0),
                    poses=[dict(time_s=t,center_uv_mm=[t,0],rotation_rad=[0,t,0])
                           for t in (0.,1.)],
                    angular=dict(angle_rad=[0,1.1],relative_qe=[[[1,1]],[[.45,1]]]))

        def capture(*args,detector,**kwargs):
            x = detector["center_uv_mm"][0]
            signal = np.array([[x,x]])*detector["exposure_s"]
            q = dict(status="MODELED",values=signal.tolist())
            return dict(emitted_W=1,response=dict(totals=dict(power_on_pixels_W=x),
                        quantities=dict(signal_electrons=q)))

        with patch.object(port_cameras,"capture",capture):
            rows = []
            for sink in (None,lambda i,r: rows.append(r)):
                advance,finish = ph._arm(spec,[[0,1]],emit=sink)
                advance(0,.4,None,None,None)
                advance(.4,1,None,None,None)
                result = finish()
                if sink is None:
                    full = result["exposures"][0]
        self.assertEqual(rows,[full])
        self.assertEqual(result["history"],[])
        self.assertNotIn("signal_e",result["exposures"][0])
        # Integral of t(1-t/2) and t over one second.
        np.testing.assert_allclose(full["signal_e"],[[1/3,.5]],atol=2e-5)
        self.assertEqual(full["collected_e"],[[.3,.3]])
        self.assertAlmostEqual(full["lost_e"],full["total_e"]-.6)
        with self.assertRaisesRegex(ValueError,"coverage"):
            ph._response(spec["angular"],[0,1.2,0],(1,2))


@unittest.skipUnless(find_spec("os_optics") and find_spec("os_photonics"),"optional engines")
class Stream(unittest.TestCase):
    def test_cross_window(self):
        from benchmarks.port_cameras import build
        job = build(4)
        job["case"]["steps"] = [dict(dt_s=.01,power_factor=f) for f in (.5,0.,.5)]
        for k in ("reflected","transmitted"):
            job[k]["tau_s"] = .004
            for row in job[k]["detector"]["quantum_efficiency"]["rows"]:
                row["qe"] *= 1e-7
        job.update(windows_s=[[0,.003],[.004,.006],[.006,.023],[.023,.03]],finite_axes=True,
                   trials=dict(count=50,seed=3,bias_adu=20),
                   calibration_rad_m=[[-10,0,10,0],[0,10,0,10]])
        full = ph.solve(**job)
        events = []
        pages = []
        checkpoint = None
        for step in full["thermal"]["steps"]:
            page = ph.solve(**job,budget=step["iterations"],checkpoint=checkpoint,
                            pixel_sink=events.append)
            pages.append(page)
            checkpoint = json.loads(json.dumps(page["checkpoint"]))
            if checkpoint:
                with self.assertRaisesRegex(ValueError,"changed"):
                    ph.solve(**job,budget=1,checkpoint=checkpoint)
                self.assertNotIn("counts",checkpoint["state"]["arms"]["reflected"])
        self.assertTrue(page["complete"])
        self.assertEqual([p["first_window"] for p in pages],[0,2,2])
        self.assertEqual(full["drift"],sum([p["drift"] for p in pages],[]))
        self.assertGreater(full["drift"][1]["trials"]["usable"],0)
        self.assertEqual(len(events),8)
        for event in events:
            self.assertEqual(event["pixels"],full["cameras"][event["arm"]]["exposures"][event["index"]])

    def test_two_budgets(self):
        from benchmarks.port_cameras import build
        job = build(4)
        job["case"]["steps"] = [dict(dt_s=.01,power_factor=f) for f in (.5,1.)]
        job.update(windows_s=[[0,.002],[.003,.005],[.005,.013],[.013,.016],[.017,.02]],
                   trials=dict(count=10,seed=3,bias_adu=20),
                   calibration_rad_m=[[-10,0,10,0],[0,10,0,10]])
        for k in ("reflected","transmitted"):
            job[k]["tau_s"] = .004
        full = ph.solve(**job)
        events,pages = [],[]
        checkpoint = None
        for _ in range(100):
            page = ph.solve(**job,budget=2,window_budget=1,checkpoint=checkpoint,
                            pixel_sink=events.append)
            self.assertLessEqual(len(page["drift"]),1)
            self.assertLessEqual(page["thermal"]["used"],2)
            pages.append(page)
            checkpoint = json.loads(json.dumps(page["checkpoint"]))
            if page["complete"]:
                break
        self.assertTrue(page["complete"])
        self.assertEqual(full["thermal"]["steps"],sum([p["thermal"]["steps"] for p in pages],[]))
        self.assertEqual(full["drift"],sum([p["drift"] for p in pages],[]))
        self.assertEqual(len(events),10)
        for event in events:
            self.assertEqual(event["pixels"],full["cameras"][event["arm"]]["exposures"][event["index"]])
