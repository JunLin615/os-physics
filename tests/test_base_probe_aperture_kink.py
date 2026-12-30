"""Cubic trace controls and the contribution of a true slope discontinuity."""
import unittest

import numpy as np

from benchmarks.base_probe_aperture_kink import jump, kernel, parts


class Kink(unittest.TestCase):
    def test_derivative(self):
        z = np.linspace(0., 100., 7)-50
        derivative = jump([0., 0., 1.], 89.)
        for signal, value in ((np.ones(7), 0.), (z, 0.), (z*z, 0.), (z**3, 0.),
                              (np.maximum(0., z), 1.), (abs(z), 2.)):
            field = np.kron([0., 0., 1.], np.kron(np.ones(12*7), signal))
            self.assertAlmostEqual(derivative @ field, value)

    def test_split(self):
        z = np.linspace(0., 100., 7)-50
        field = np.kron([0., 0., 1.], np.kron(np.ones(12*7), np.maximum(0., z)))
        args = [0., 0., 1.], [(-6, -4), (-4, -2)], (77, 54)
        rows = parts(*args, 4)-parts(*args, 0)
        total, kink, leftover = (rows @ field).reshape(3, 10)
        np.testing.assert_allclose(total, kink, atol=1e-14, rtol=0)
        np.testing.assert_allclose(leftover, 0., atol=1e-14, rtol=0)
        self.assertAlmostEqual(total[4], .5)
        self.assertEqual(kernel(48.), 0.)
        self.assertEqual(kernel(51.), .125)
