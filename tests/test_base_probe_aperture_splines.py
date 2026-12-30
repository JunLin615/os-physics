"""Check cubic joins by independent one-sided nodal differences."""
import unittest

import numpy as np

from benchmarks.base_probe_aperture_splines import spline


class Spline(unittest.TestCase):
    def test_continuity(self):
        jumps = np.array([[2, -9, 18, -22, 18, -9, 2],
                          [1, -4, 5, 0, -5, 4, -1],
                          [1, -3, 3, -2, 3, -3, 1]])
        for c in range(4):
            z = spline(c)
            self.assertEqual(z.shape, (7, 7-c))
            np.testing.assert_allclose(z.T @ z, np.eye(7-c), atol=1e-14, rtol=0)
            if c:
                np.testing.assert_allclose(jumps[:c] @ z, 0., atol=1e-13, rtol=0)
            if c < 3:
                self.assertEqual(np.linalg.matrix_rank(jumps[c:] @ z), 3-c)

    def test_global_cubic(self):
        x = np.linspace(-1., 1., 7)
        for c in range(4):
            z = spline(c)
            for p in range(4):
                np.testing.assert_allclose(z @ z.T @ x**p, x**p, atol=1e-14, rtol=0)
        with self.assertRaises(ValueError):
            spline(True)
