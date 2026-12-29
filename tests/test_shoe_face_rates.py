import unittest

import numpy as np

from benchmarks.shoe_face import equations, study
from benchmarks.shoe_face_rates import rates, integrate
from benchmarks.shoe_folds import dense_coupon


class Rates(unittest.TestCase):
    def test_stress_derivatives(self):
        mechanics = dense_coupon(nodal=True)[0]
        start = np.array([1., 8., 2., 10., 1., 11., 0., 14.])
        _, _, area, ds = mechanics(start, nodal_tangent=True)
        self.assertTrue(0 < area < 1e-4)
        for h, expected in zip(1e-4*np.eye(8), ds.T):
            fd = (mechanics(start+h)[0]-mechanics(start-h)[0])/2e-4
            np.testing.assert_allclose(fd, expected, rtol=1e-6, atol=.001)

    def test_discrete_limit(self):
        start = np.arange(8.)+4
        rate, power, area = rates()(start, 290.)
        step = equations(start, 290.)
        h = 1e-6
        plus = step(start+h*rate, h)[0]
        minus = step(start-h*rate, -h)[0]
        np.testing.assert_allclose((plus-minus)/(2*h), 0., atol=1e-8)
        self.assertLess(power, 0.)
        self.assertGreater(area, 0.)

    def test_partial(self):
        initial = study()["trials"][1]["end_K"]
        last = integrate(initial)[-1]
        self.assertAlmostEqual(last["area_m2"]*1e6, 25.21144, places=4)
        self.assertAlmostEqual(last["cumulative_inward_J"], -2.673133, places=5)
        with self.assertRaises(ValueError):
            integrate(initial, rtol=0.)
