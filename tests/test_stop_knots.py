import unittest
from fractions import Fraction as Q

import numpy as np

from os_physics._stop_acceleration import _min_velocity, knot_velocity
from os_physics.stop_motion import solve


class CommonKnot(unittest.TestCase):
    def trial(self, rise, shared):
        return solve(.5, 2., [0., 1., 2.], [[-.125]*6, [rise-.125]*6, [-.125]*6],
                     [[0.]*6]*3, velocity_error_m_s=[[0.]*6, [1.]*6, [0.]*6],
                     acceleration_m_s2=[[1.]*6]*2, shared_velocity=shared, panels=32)

    def test_opposite_velocity_requirements(self):
        self.assertTrue(self.trial(.375, False)["intervals"])
        with self.assertRaisesRegex(ValueError, "common knot"):
            self.trial(.375, True)

    def test_unique_middle_velocity(self):
        trial = self.trial(.25, True)
        np.testing.assert_array_equal(trial["shared_velocity_m_s"], 0.)
        lo, hi = trial["impulse_N_s"]
        self.assertLess(lo, 1/12)
        self.assertGreater(hi, 1/12)
        self.assertLess(hi-lo, .01)
        with self.assertRaises(ValueError):
            self.trial(.25, 1)

    def test_supporting_endpoint(self):
        # Opposite velocity cap zero, unit acceleration and duration.
        self.assertEqual(_min_velocity(Q(-1), Q(0), Q(1)), Q(-3, 2))
        self.assertEqual(_min_velocity(Q(7, 16), Q(0), Q(1)), Q(1, 2))
        low = _min_velocity(Q(3, 8), Q(0), Q(1))
        self.assertGreaterEqual((1-low)**2, Q(1, 2))
        self.assertLess((1-low)**2-Q(1, 2), Q(1, 2**60))
        self.assertEqual(_min_velocity(Q(1), Q(2), Q(0)), Q(1))

    def test_witness_histories(self):
        # Construct dyadic, piecewise constant accelerations. Keep each
        # true knot at a random edge of its input bands.
        rng = np.random.default_rng(421)
        t = np.array([0., .25, .75, 1.75, 2., 3.])
        h = np.diff(t)[:, None]
        a = rng.integers(-8, 9, size=(len(h), 6))/8
        v = np.vstack([np.zeros(6), (h*a).cumsum(axis=0)])
        p = np.vstack([np.zeros(6), (.5*h*(v[:-1]+v[1:])).cumsum(axis=0)])
        vp = rng.integers(-5, 6, size=v.shape)/128
        pp = rng.integers(-5, 6, size=p.shape)/1024
        windows = knot_velocity(t, p+pp, v+vp, abs(pp), abs(vp), abs(a))
        self.assertTrue((windows[:, :, 0] <= v).all())
        self.assertTrue((windows[:, :, 1] >= v).all())
