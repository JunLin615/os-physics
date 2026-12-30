import unittest

import numpy as np

from benchmarks.feedback_walk import L, intersect


class Walk(unittest.TestCase):
    def test_translation(self):
        u = np.tile([1e-6, -3e-6, -2e-6], (6, 1))
        target = [.0003, .0004, 0.]
        row = intersect(u, target, 45.)
        np.testing.assert_allclose(row["point_m"], [.000297, .000403, 0.], atol=1e-16)
        self.assertAlmostEqual(row["angle_deg"], 45.)
        self.assertLess(row["projected_error_m"], 1e-15)
        np.testing.assert_allclose(intersect(u, target, 45., follow=True)["point_m"], target)
        with self.assertRaisesRegex(ValueError, "outside"):
            intersect(u, [0., .0001, 0.], 45.)

    def test_quadratic_height(self):
        x = L*np.array([0., 1., 0., .5, .5, 0.])
        u = np.zeros((6, 3))
        u[:, 2] = 40*x*x
        row = intersect(u, [.0004, .0002, 0.], 45.)
        exact = (1-np.sqrt(1-160*.0004))/80
        self.assertAlmostEqual(row["point_m"][0], exact, places=14)
        self.assertAlmostEqual(row["angle_deg"], 45+np.degrees(np.arctan(80*exact)), places=10)
        u[:, 2] *= 20
        with self.assertRaisesRegex(RuntimeError, "injectivity"):
            intersect(u, [0., .0002, 0.], 45.)
