"""Analytic displacement and aperture checks without scikit-fem."""
import unittest

import numpy as np

from benchmarks.base_probe_cubic import assemble, weights


class Cubic(unittest.TestCase):
    def test_clamped_linear_motion(self):
        # u=(x,0,0), or a simple transverse shear u=(0,x,0).
        for p in (2, 3):
            M, K, L = assemble(1, p)
            x = np.repeat(np.linspace(0., .2, 2*p+1)[1:], (p+1)**2)
            for i, factor in enumerate((3, 1)):
                u = np.kron(np.eye(3)[i], x)
                self.assertAlmostEqual(u @ M @ u, 1200*.002*.2**2/3, places=14)
                self.assertAlmostEqual(u @ K @ u, factor*480000*.002, places=9)
                np.testing.assert_allclose(u @ L, 1200*.002*.1*np.eye(3)[i],
                                           atol=1e-15, rtol=0.)

    def test_cubic_moment(self):
        for n in (1, 2, 3):
            nodes = np.linspace(0., 100., 3*n+1)
            for c, width in [(0., 0.), (50., 0.), (100., 0.), (77., 4.), (50., 12.)]:
                row = weights(n, 3, c, width)
                self.assertAlmostEqual(row @ nodes**3, c**3+c*width**2/4)
        with self.assertRaises(ValueError):
            weights(2, 3, 77, 47)
