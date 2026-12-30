import unittest

import numpy as np

from benchmarks.shoe_partner_moments import moments, slab_grid
from benchmarks.shoe_partner_temperature import layout
from benchmarks.shoe_partner_square import motion


class Moments(unittest.TestCase):
    def test_volume_and_linear_precision(self):
        c = layout(motion(.002, "reset"))[2]
        for shoe, cap in ((True, c[:8]), (False, c[8:])):
            grid = slab_grid(3, shoe, 2)
            x = np.array(grid["nodes_m"])
            coarse = slab_grid(1, shoe, 1)
            target = np.array(coarse["nodes_m"])[coarse["tetrahedra"]]
            M, B, G = moments(3, 2, shoe)
            np.testing.assert_allclose(M.sum(axis=1), 1., atol=1e-14)
            np.testing.assert_allclose(M @ x, target.mean(axis=1), atol=1e-16)
            np.testing.assert_allclose(B.sum(axis=0), M.mean(axis=0), atol=1e-15)
            np.testing.assert_allclose(B.sum(axis=1), cap/cap.sum(), atol=1e-15)
            np.testing.assert_allclose(G, moments(1, 1, shoe)[2], atol=1e-15)
            self.assertGreaterEqual(B.min(), -1e-15)

    def test_through_depth_kink(self):
        # For x smallest, middle or largest on the unit cube simplex,
        # x has density 3(1-x)^2, 6x(1-x) or 3x^2 respectively.
        for shoe, size in ((True, .02), (False, .001)):
            x = np.array(slab_grid(3, shoe, 2)["nodes_m"])[:, 0]/size
            a = np.unique(x)[1]
            T = np.maximum(x-a, 0.)
            M, B, G = moments(3, 2, shoe)
            v, w = np.polynomial.legendre.leggauss(3)
            u = a+(v+1)*(1-a)/2
            ref = np.array([3*(1-u)**2, 6*u*(1-u), 3*u**2]) @ (w*(u-a)*(1-a)/2)
            np.testing.assert_allclose(M @ T, ref[[0, 0, 1, 2, 2, 1]], atol=1e-14)
            if not shoe:
                np.testing.assert_allclose(np.linalg.solve(G, B @ T), (1-a)**2/2, atol=1e-14)
