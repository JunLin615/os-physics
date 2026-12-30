from fractions import Fraction
import unittest

import numpy as np

from os_physics.stop_motion import solve as motion
from os_physics.stop_reach import solve


class InteriorKnots(unittest.TestCase):
    def setUp(self):
        self.case = dict(times_s=[0, 1], penetration_m=[[0]*6]*2, velocity_m_s=[[0]*6]*2,
                         acceleration_m_s2=[[1]*6])

    def test_midpoint(self):
        row = solve(**self.case, subdivisions=2, project=True)["nodes"][0]
        # Reachable with +1, -1, +1 for 1/4, 1/2, 1/4 s and its negative.
        np.testing.assert_allclose(row["penetration_range_m"][1], [-1/16, 1/16])
        v = .5*(2**.5-1)
        np.testing.assert_allclose(row["velocity_range_m_s"][1], [-v, v])

    def test_duration_and_nonuniform_knots(self):
        out = solve([-1, 0, 2], [[1]*6, [3]*6, [7]*6], [[2]*6]*3, [[0]*6]*2,
                    subdivisions=3, project=True)
        self.assertEqual(out["expanded_times_s"], ["-1", "-2/3", "-1/3", "0", "2/3", "4/3", "2"])
        for time, pair in zip(out["expanded_times_s"], out["nodes"][0]["penetration_range_m"]):
            exact = 3+2*Fraction(time)
            self.assertLessEqual(pair[0], exact)
            self.assertGreaterEqual(pair[1], exact)

    def test_contact_impulse(self):
        base = motion(1., 1., **self.case, joint_knots=True, panels=32)
        out = motion(1., 1., **self.case, joint_knots=True, panels=32, subdivisions=2)
        self.assertEqual(out["expanded_status"], "feasible")
        lo, hi = out["impulse_N_s"]
        self.assertEqual(lo, 0.)
        self.assertGreaterEqual(hi, 1/32)  # integrated uniform bang-bang excursion
        self.assertLess(hi, .9*base["impulse_N_s"][1])

    def test_reject(self):
        for bad in (True, 0, 1.5):
            with self.assertRaises(ValueError):
                solve(**self.case, subdivisions=bad)
        for options in (dict(subdivisions=2), dict(joint_knots=True, subdivisions=3)):
            with self.assertRaises(ValueError):
                motion(1., 1., **self.case, **options)
