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

    def test_reaction_with_cross_mass(self):
        # Physical u=t², v=2t. Pitch is half u plus the response
        # to the constrained forcing 2*(t/2) + 3*u + 3*(1/6)*v.
        def states(x):
            t = 2*x
            pitch = .5*t*t+t**3/3+t**4/4
            return np.array([t*t, pitch, 4*t, 2*(t+t*t+t**3)])

        sol = SimpleNamespace(t=np.array([0., .28, .65, 1.]), sol=states)
        moments = dict(pads=np.zeros(2), stop=np.zeros(2), pitch=np.array([0., 1.]),
                       pin_force=2., pin_bulk=np.array([3., 0.]), pin_mass=np.array([.5, 0.]))
        a, b = .73, 2.
        result = components(sol, moments, 0., 2., (a, b), 1/6)
        self.assertAlmostEqual(result["pin_mass_nrad"], (b**3-a**3)/(6*(b-a)))
        self.assertAlmostEqual(result["pin_drag_nrad"], (b**4-a**4)/(24*(b-a)))
        self.assertAlmostEqual(result["pin_force_nrad"], result["pin_drag_nrad"])
        self.assertAlmostEqual(result["pin_bulk_nrad"], (b**5-a**5)/(20*(b-a)))
        self.assertAlmostEqual(result["discrepancy_nrad"], 0., places=14)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            window_kernel(np.array([0.]), 1., 1., (.1, .2))
        with self.assertRaises(ValueError):
            check(beta=-.1)
