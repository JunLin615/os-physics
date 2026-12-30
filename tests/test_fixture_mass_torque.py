from types import SimpleNamespace
import unittest

import mpmath as mp
import numpy as np

from benchmarks.fixture_mass_torque import check, components, window_kernel


class AngularBalance(unittest.TestCase):
    def test_short_window(self):
        for alpha in (1.e-9, .003):
            a, b = .4, .9
            times = np.array([.1, .3, .8, .99])
            with mp.workdps(60):
                def area(edge, t):
                    h = max(mp.mpf(edge)-t, 0)
                    z = mp.mpf(alpha)*h
                    return (z+mp.expm1(-z))/mp.mpf(alpha)**2
                target = [float((area(b, t)-area(a, t))/(b-a)) for t in times]
            np.testing.assert_allclose(window_kernel(times, alpha, 1., (a, b)),
                                       target, rtol=1.e-14, atol=0.)

    def test_affine_moment(self):
        # Angular acceleration = 5 t - 2 t. Pitch = t³/2 at zero drag.
        sol = SimpleNamespace(t=np.array([0., .2, .42, .83, 1.]),
                              sol=lambda x: np.array([2*x, .5*(2*x)**3]))
        moments = dict(pads=np.array([5., 0.]), stop=np.array([-2., 0.]),
                       pitch=np.array([0., 1.]))
        a, b = .53, 2.
        result = components(sol, moments, 0., 2., (a, b))
        expected = (b**4-a**4)/(8*(b-a))
        self.assertAlmostEqual(result["pads_nrad"], 5*expected/3)
        self.assertAlmostEqual(result["stop_nrad"], -2*expected/3)
        self.assertAlmostEqual(result["discrepancy_nrad"], 0., places=14)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            window_kernel(np.array([0.]), 1., 1., (.1, .2))
        with self.assertRaises(ValueError):
            check(beta=-.1)
