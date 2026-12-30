import unittest

import numpy as np

from benchmarks.layer_positive import bernstein, positive
from benchmarks.layer_taper_work import shape, quadrature


class PositiveTrace(unittest.TestCase):
    def test_basis(self):
        points, _ = quadrature()
        c = np.array([1., 0., .25, .5, .125, .75])
        v = c.copy()
        v[3:] = c[3:]/2+(c[:3]+np.roll(c[:3], -1))/4
        np.testing.assert_allclose(bernstein(points) @ c, shape(points) @ v, atol=1e-15)
        self.assertGreaterEqual(bernstein(points).min(), 0)
        np.testing.assert_allclose(bernstein(points).sum(axis=1), 1, atol=1e-15)

    def test_clipped_area(self):
        x = np.array([[0., 0., 0.], [0., 1., 0.], [0., 0., 1.], [0., 1., 1.]])
        faces = [[0, 1, 2], [1, 3, 2]]
        edges = [[0, 1], [1, 2], [2, 0], [1, 3], [3, 2]]
        for size in (.5, 1.):
            v, info = positive(x, faces, edges, size, size)
            self.assertTrue(0 <= min(v) <= max(v) <= 1)
            self.assertAlmostEqual(info["area_ratio"], 1, places=13)
            self.assertAlmostEqual((v[4:7].sum()+v[[5, 7, 8]].sum())/6, size**2/9)
            if size == 1:
                self.assertAlmostEqual(info["outside_fraction"], 0)
            else:
                self.assertGreater(info["outside_fraction"], 0)
