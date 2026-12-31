import json
import unittest
import numpy as np

from os_physics.stage_cycles import stream
from test_stage_servo import carriage
from test_stage_variation import hot


def study(job, **kw):
    settings = dict(limits={"pose_m_rad/0/0":1e-10},max_cycles=8,
                    confirmations=2,event_tolerance_s=1e-7)
    return list(stream(job, **dict(settings,**kw)))


class Repeat(unittest.TestCase):
    def test_decay(self):
        job = carriage()
        job["motion"]["thermal"] = dict(initial_K=300.,capacity_J_K=.001,
            baths=dict(room=dict(temperature_K=310.,conductance_W_K=1.)))
        records = study(job,limits={"temperature_K":.1,"pose_m_rad/0/0":1e-10})
        for i, entry in enumerate(records[1:]):
            error = 10*np.exp(-i)*(1-np.exp(-1))
            self.assertAlmostEqual(entry["comparison"]["max_change"]["temperature_K"],error)
        self.assertEqual(len(records),8)
        self.assertTrue(records[-1]["confirmed"])

    def test_forced_and_resumed(self):
        job = hot()
        job["motion"]["times_s"][-1] = .0008
        job["travel_m"][1] = [1e-7]
        records = study(job,queue_tolerance_N=0.,max_cycles=3,limits={"pose_m_rad":1.})
        self.assertFalse(records[-1]["confirmed"])
        self.assertGreater(records[1]["comparison"]["queue_drift_N"],0.)
        saved = json.loads(json.dumps(records[0]["result"]["motion"]["restart"]))
        resumed = study(job,restart=saved,queue_tolerance_N=0.,max_cycles=2,limits={"pose_m_rad":1.})
        self.assertEqual(records[2],dict(resumed[-1],cycle=3))
        self.assertIn("initial",job["motion"])

    def test_validation(self):
        with self.assertRaisesRegex(ValueError,"whole controller"):
            study(hot(),queue_tolerance_N=.1)
        with self.assertRaisesRegex(ValueError,"numeric stage"):
            study(carriage(),limits={"pads/no":1.})
        job = carriage()
        job["travel_m"][-1] = [1e-8]
        with self.assertRaisesRegex(ValueError,"close travel"):
            study(job)

    def test_forced_limit_cycle(self):
        from scipy.linalg import expm
        job = carriage()
        job["motion"]["times_s"] = [0.,.0005,.001]
        job["travel_m"][1] = [1e-7]
        limits = {"pose_m_rad/0/0":1e-13,"velocity_m_rad_s/0/0":1e-9}
        end = study(job,limits=limits,max_cycles=12)[-1]
        self.assertTrue(end["confirmed"])
        # One kg, critically damped. Each half of the prescribed cubic
        # stroke has an affine acceleration. Compose exact half maps.
        dt = .0005
        def half(distance):
            a = 6*distance/dt**2
            matrix = [[0.,1.,0.,0.],[-16e6,-8000.,2*a/dt,6-a],[0.,0.,0.,1.],[0.]*4]
            return expm(np.array(matrix)*dt)[np.ix_([0,1,3],[0,1,3])]
        up = half(1e-7)
        period = half(-1e-7) @ up
        initial = np.linalg.solve(np.eye(2)-period[:2,:2],period[:2,2])
        mid = up @ np.r_[initial,1.]
        samples = end["result"]["motion"]["samples"]
        for sample, state in zip(samples,[initial,mid,initial]):
            self.assertAlmostEqual(sample["pose_m_rad"][0][0],state[0],places=13)
            self.assertAlmostEqual(sample["velocity_m_rad_s"][0][0],state[1],places=9)
