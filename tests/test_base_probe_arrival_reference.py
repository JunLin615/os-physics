import unittest

import numpy as np

from benchmarks.base_probe_arrival_reference import bounds, split_bounds, study
from benchmarks.base_probe_arrival_patch import study as patch


class Reference(unittest.TestCase):
    def test_equal_strip_norms_and_guards(self):
        for tangent in (True, False):
            first, next_time, original, centred = bounds(1e-5, 1e-5, 1e-5, tangent)
            self.assertLess(first, .004714)
            self.assertGreater(next_time, .004735)
            np.testing.assert_allclose(original, centred, rtol=1e-14, atol=0.)
        for args in ((1e-5, .01, .003), (1e-5, .02, .001),
                     (1e-5, 0., .001), (1e-5, .01, .007), (.00095, .01, .001)):
            with self.assertRaises(ValueError):
                bounds(*args, False)

    def test_tent_density_and_gradient_norms(self):
        r, y, z = .00001, .01, .001
        first, _, _, centred = bounds(r, y, z, True)
        _, _, axial, _ = bounds(r, y, z, False)
        w = np.sqrt((2/(3*r)+2/(3*y))*(1/(2*r)+1/(2*z)))
        d = np.sqrt((2/r**3+2/y**3)*(1/(2*r)+1/(2*z)))
        theta = np.linspace(0, np.pi/2, 10001)
        h = .0047141-first
        factor = np.cos(theta)*(2/np.sqrt(640)+np.sin(theta)*d*h/(2*w))
        self.assertAlmostEqual(centred[0]/axial[0], w*r*np.sqrt(factor.max()/(2/40)), places=7)

    def test_reference_replacement_preserves_original_reading(self):
        out = study(2, 2, 4, tangent=True)
        np.testing.assert_allclose(out["original_m"], patch(2, 2, 4, tangent=True)["volume_m"],
                                   atol=1e-18)
        self.assertLess(out["centred_upper_m"][0], .51*out["original_upper_m"][0])
        self.assertGreater(abs(out["first_minus_second_m"][0]), 1e-15)


    def test_local_trace_and_analytic_depth_norms(self):
        from scipy.integrate import quad

        funcs = (lambda x: (1-x)**2, lambda x: x**2, lambda x: (2-x)**2)
        for f, norm2 in zip(funcs, (.25, .25, 1.25), strict=True):
            value = quad(lambda x: f(x)*np.exp(-2*x), 0., np.inf)[0]
            self.assertAlmostEqual(value, norm2)
        for tangent in (True, False):
            improved, rates = split_bounds(1.e-5, .01, .001, tangent)
            _, _, _, centred = bounds(1.e-5, .01, .001, tangent)
            self.assertTrue(np.all(improved < centred))
            self.assertTrue(np.all(improved > 0.))
            self.assertEqual(rates is not None, tangent)
            self.assertLess(improved[0], 3.31e-16 if tangent else 9.15e-17)

    def test_compensating_continuation(self):
        from scipy.integrate import quad

        # h=1, unit jerk. Integrated absolute force, primitive and cancellation.
        force = lambda t: t if t < 1. else t-2.
        self.assertAlmostEqual(quad(force, 0., 2.)[0], 0.)
        self.assertAlmostEqual(quad(lambda t: abs(force(t)), 0., 2.)[0], 1.)
        primitive = lambda t: .5*min(t, 2.-t)**2
        self.assertAlmostEqual(quad(primitive, 0., 2.)[0], 1./3)
        for tangent in (True, False):
            old, _ = split_bounds(1.e-5, .01, .001, tangent)
            improved, _ = split_bounds(1.e-5, .01, .001, tangent, balanced=True)
            self.assertTrue(np.all(improved < old))
            self.assertTrue(np.all(improved > 0.))
            self.assertLess(improved[1], 5.88e-15 if tangent else 3.43e-15)
