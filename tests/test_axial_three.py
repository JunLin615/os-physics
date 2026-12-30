import unittest
from benchmarks.axial_three import compare, branches
import numpy as np


class Three(unittest.TestCase):
    def test_tangents(self):
        signs, tangents, poses = branches()
        for s, K, pose in zip(signs, tangents, poses):
            self.assertGreaterEqual(np.linalg.eigvalsh(K).min(), -1e-14)
            np.testing.assert_allclose(K.sum(axis=0), .4*pose[0], atol=1e-15)
            np.testing.assert_allclose(K[2]-K[0], .1*pose[1], atol=1e-15)
            np.testing.assert_allclose(K, K.T, atol=1e-15)

    def test_direct_rates(self):
        rows = compare(4, 1e-6)
        for row in rows:
            self.assertLess(max(map(abs, row["installed_minus_direct_N"])), .002)
            self.assertLess(max(map(abs, row["installed_minus_direct_K"])), .0001)
        self.assertLess(rows[2]["right_free_nm"], 0.)
        self.assertLess(rows[2]["right_overlap_nm"], -60.)
