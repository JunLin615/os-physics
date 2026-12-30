from fractions import Fraction
import unittest

import numpy as np

from benchmarks.base_probe_ritz_integrals import analytic, assemble, line, patch, study


class LegendreIntegrals(unittest.TestCase):
    def test_clamped_linear(self):
        (mass, stiffness, mixed), force = line(1, 2, True)
        np.testing.assert_allclose(mass, [[4*.2/3]])
        np.testing.assert_allclose(stiffness, [[20.]])
        np.testing.assert_allclose(mixed, [[2.]])
        np.testing.assert_allclose(force, [.2])

    def test_polynomial_average(self):
        np.testing.assert_allclose(patch(3, Fraction(0), Fraction(1)), [1., .5, 0., -.125])

    def test_against_gauss(self):
        M, K, F, r = analytic(2)
        m, k, f = assemble(2)
        np.testing.assert_allclose(M, m, atol=5e-14)
        np.testing.assert_allclose(K, k, atol=1e-7)
        np.testing.assert_allclose(F, f, atol=5e-14)
        self.assertAlmostEqual(float(r.max()), 2.)
        self.assertLess(study(2)["estimate_m"], 1e-10)
