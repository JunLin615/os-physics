import unittest

import numpy as np

from benchmarks.panel_grading import graded
from os_physics import solve


class Graded(unittest.TestCase):
    def setUp(self):
        self.model = dict(kind="mesh", shape=[3, 4, 1], size_m=[2, 3, 1],
                          origin_m=[1, 2, 3], frame="bench", mirror_axes="y")

    def test_reflected_volume(self):
        fractions = dict(x=[0, .5, .9, 1], y=[0, .1, .5, .9, 1])
        m = solve(dict(self.model, axis_fractions=fractions))
        self.assertEqual(m["axis_fractions"], fractions)
        x = np.asarray(m["nodes_m"])
        np.testing.assert_allclose(np.unique(x[:, 0]), [1., 2., 2.8, 3.])
        cells = x[m["tetrahedra"]]
        volume = np.linalg.det(cells[:, 1:]-cells[:, :1])/6
        self.assertTrue((volume > 0).all())
        self.assertAlmostEqual(sum(volume), 6.)
        self.assertAlmostEqual(min(volume), .2*.3/6)
        self.assertAlmostEqual(max(volume), 1.2/6)

    def test_invalid(self):
        for bad in (dict(x=[0, 1]), dict(x=[0, .5, .5, 1]), dict(x=[.1, .2, .3, 1]),
                    dict(x=[0, .1, .2, .9]), dict(y=[0, .1, .2, .8, 1]), dict(u=[0, 1])):
            with self.assertRaises(ValueError):
                solve(dict(self.model, axis_fractions=bad))
        with self.assertRaisesRegex(ValueError, "spacing"):
            solve(dict(self.model, axis_fractions=dict(x=[0., 1e-20, .1, 1.])))

    def test_same_budget(self):
        uniform, fine = (graded(4, 4, 2, p) for p in (1, 2))
        self.assertEqual(uniform["shape"], fine["shape"])
        self.assertEqual(uniform["hot_s"]["consistent"], [0., 0.])
        self.assertGreater(fine["hot_s"]["consistent"][0], .009)
        self.assertLess(fine["hot_s"]["consistent"][1], fine["hot_s"]["continuum"][0])
