import unittest

import numpy as np
from scipy.linalg import expm

from benchmarks.shoe_strip_depth import compare


class StripDepth(unittest.TestCase):
    def test_tensor_mean_matches_depth_chain(self):
        for n, m in ((8, 1), (16, 2)):
            r = compare(n, divisions=m, tensor_mass=True)
            # Independent 1D layer integral equations, per square metre.
            widths = .02*np.diff(np.linspace(0., 1., n+1)**2)
            capacity = 5e5*(np.r_[0., widths]+np.r_[widths, 0.])
            B = np.diff(np.eye(n+1), axis=0)
            K = B.T @ np.diag(10./widths) @ B
            energy = np.zeros(n+1)
            energy[0] = r["load_J"]/1e-4
            implicit = np.linalg.solve(np.diag(capacity)+.001*K, energy)
            matrix = np.zeros((n+2, n+2))
            matrix[:-1, :-1] = -.001*K/capacity[:, None]
            matrix[:-1, -1] = energy/capacity
            self.assertAlmostEqual(r["implicit_K"], implicit[0], delta=1e-15)
            self.assertAlmostEqual(r["continuous_K"], expm(matrix)[0, -1], delta=1e-15)

    def test_tetrahedral_overshoot(self):
        coarse, fine = compare(16), compare(32)
        self.assertEqual(coarse["load_J"], fine["load_J"])
        self.assertLess(coarse["implicit_K"], coarse["slab_implicit_K"])
        self.assertGreater(fine["implicit_K"], fine["slab_implicit_K"])
        self.assertGreater(fine["continuous_K"], fine["half_space_continuous_K"])
        self.assertTrue(fine["pair_exceeded"])
        self.assertLess(max(abs(v) for v in fine["defects_J"]), 1e-17)
