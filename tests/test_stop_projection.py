import unittest

import numpy as np

from os_physics.stop_motion import solve as motion
from os_physics.stop_reach import solve


class Projection(unittest.TestCase):
    def test_saturation(self):
        inputs = dict(times_s=[0, 1, 2], penetration_m=[[-.25]*6, [0]*6, [.25]*6],
                      velocity_m_s=[[0]*6, [-.125]*6, [0]*6], acceleration_m_s2=[[1]*6]*2,
                      node_error_m=[[0]*6, [.25]*6, [0]*6], velocity_error_m_s=[[0]*6, [.125]*6, [0]*6])
        separate = motion(1., 1., **inputs, shared_velocity=True)
        for shared in (False, True):
            joint = motion(1., 1., **inputs, shared_velocity=shared, joint_knots=True, impulse_center=True)
            self.assertEqual(joint["joint_status"], "feasible")
            np.testing.assert_array_equal(joint["shared_penetration_m"][1], 0.)
            np.testing.assert_array_equal(joint["shared_velocity_m_s"], 0.)
            lo, hi = joint["impulse_N_s"]
            self.assertLess(lo, .125)
            self.assertGreater(hi, .125)
            self.assertLess(hi, .5*separate["impulse_N_s"][1])
        inputs["penetration_m"][-1] = [.375]*6
        with self.assertRaisesRegex(ValueError, "joint knots"):
            motion(1., 1., **inputs, joint_knots=True)

    def test_curved_speed_limit(self):
        # 2*(1/4 + v/2 - v²/4) >= 1/4, so v >= 1-sqrt(1.5).
        out = solve([0, 1, 2], [[0]*6, [.25]*6, [.25]*6], [[0]*6, [-.125]*6, [0]*6], [[1]*6]*2,
                    node_error_m=[[0]*6, [.25]*6, [0]*6], velocity_error_m_s=[[0]*6, [.125]*6, [0]*6],
                    project=True)
        lo, hi = out["nodes"][0]["velocity_range_m_s"][1]
        self.assertEqual(hi, 0.)
        self.assertLessEqual(lo, 1-1.5**.5)
        self.assertGreater(lo, -.225)

    def test_preserve_witness(self):
        rng = np.random.default_rng(7168)
        t = np.array([0., .5, 1., 1.25])
        h = np.diff(t)[:, None]
        a = rng.integers(-4, 5, size=(len(h), 6))/4
        v = np.vstack([np.zeros(6), (h*a).cumsum(axis=0)])
        p = np.vstack([np.zeros(6), (.5*h*(v[:-1]+v[1:])).cumsum(axis=0)])
        dv = rng.integers(-5, 6, size=v.shape)/128
        dp = rng.integers(-5, 6, size=p.shape)/1024
        out = solve(t, p+dp, v+dv, abs(a), node_error_m=abs(dp), velocity_error_m_s=abs(dv), project=True)
        for key, target in (("penetration_range_m", p), ("velocity_range_m_s", v)):
            bounds = np.stack([node[key] for node in out["nodes"]], axis=1)
            self.assertTrue((bounds[..., 0] <= target).all())
            self.assertTrue((bounds[..., 1] >= target).all())
