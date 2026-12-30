import unittest

import numpy as np

from benchmarks.base_probe_cut import joint_doublet


class CommonOrientation(unittest.TestCase):
    def test_independent_zeros_cannot_coincide(self):
        # Errors trace a circle of radius 1/sqrt(2). Each crosses zero.
        row = joint_doublet(np.ones(2), np.eye(2), np.full(2, -.5))
        self.assertAlmostEqual(row["min_max_abs_m"], .5)
        np.testing.assert_allclose(np.abs(row["errors_m"]), .5)

    def test_rotation_and_direct_search(self):
        read = np.array([1., -2.])
        response = np.array([[.1, .7], [-.5, -.9]])
        offset = np.array([.3, -.4])
        theta = np.arange(20000)*np.pi/20000
        grid = np.array([np.cos(theta), np.sin(theta)])
        direct = offset[:, None]+(read @ grid)*(response.T @ grid)
        sampled = np.abs(direct).max(axis=0).min()
        for q in (np.eye(2), np.array([[3, 4], [-4, 3]])/5):
            row = joint_doublet(q @ read, q @ response, offset)
            self.assertLessEqual(row["min_max_abs_m"], sampled+1e-15)
            self.assertGreater(row["min_max_abs_m"], sampled-.0005)
            angle = row["basis_angle_rad"]
            v = np.array([np.cos(angle), np.sin(angle)])
            np.testing.assert_allclose(row["errors_m"], offset+(v @ q @ read)*(v @ q @ response))
