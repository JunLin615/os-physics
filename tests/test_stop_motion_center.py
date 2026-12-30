import unittest

import numpy as np

from os_physics.stop_motion import solve


class MotionCenter(unittest.TestCase):
    x = np.array([0., 1., 0., .5, .5, 0.])

    def test_quadratic_and_orientation(self):
        # Mean of x² over the reference triangle is 1/6.
        data = solve(.5, 12., [0., 1.], [self.x**2]*2, [[0.]*6]*2,
                     impulse_center=True, panels=1, depth=0)
        for key in ("impulse_center_barycentric", "vertex_impulse_N_s"):
            np.testing.assert_allclose(data[key], [[.2, .2], [.6, .6], [.2, .2]])

    def test_moving_pressure(self):
        # p=x+t-1 gives compression t³/3 and x centroid 1-t/2.
        t = [0., .25, 1.]
        args = (.5, 2., t, [self.x+s-1 for s in t], [[1.]*6]*3)
        data = solve(*args, impulse_center=True, panels=32)
        for row, expected in ((data, .6), (data["intervals"][0], .9)):
            lo, hi = row["impulse_center_barycentric"][1]
            self.assertLess(lo, expected)
            self.assertGreater(hi, expected)
            self.assertLess(hi-lo, .1)
        self.assertEqual(data["impulse_N_s"], solve(*args, panels=32)["impulse_N_s"])

    def test_velocity_error(self):
        # p=1 ± 6 x t(1-t) would open the face. Use half this speed
        # to stay closed. Integrated penetration = 1 ± x/2.
        data = solve(.5, 2., [0., 1.], [[1.]*6]*2, [[0.]*6]*2,
                     velocity_error_m_s=[3*self.x]*2, impulse_center=True)
        for sign in (-1, 1):
            moment = 1/3+sign/12
            center = moment/(1+sign/6)
            for key, exact in (("impulse_center_barycentric", center), ("vertex_impulse_N_s", moment)):
                lo, hi = data[key][1]
                self.assertLess(lo, exact)
                self.assertGreater(hi, exact)

    def test_zero_and_uncertain(self):
        args = (.5, 2., [0., 1.], [[0.]*6]*2, [[0.]*6]*2)
        for change in ({}, dict(fourth_derivative_m_s4=[[1.]*6]), dict(acceleration_m_s2=[[1.]*6])):
            data = solve(*args, impulse_center=True, **change)
            self.assertIsNone(data["impulse_center_barycentric"])
        with self.assertRaises(ValueError):
            solve(*args, impulse_center=1)
