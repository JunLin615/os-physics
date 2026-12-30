from fractions import Fraction as F
import unittest

import numpy as np

from benchmarks.shoe_storage import exact, run


class Capacity(unittest.TestCase):
    def test_orientation_and_sum(self):
        x = np.array([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]])
        self.assertEqual(exact(x, [[0, 1, 2, 3], [1, 0, 2, 3]], 1.), [F(1, 2)]*4)
        with self.assertRaises(ValueError):
            exact(x, [[0, 1, 1, 3]], 1.)

    def test_default_pressure_tolerance(self):
        for method in ("native", "triple", "rounded"):
            row = run(method, .01)
            self.assertEqual(row["iterations"], 1)
            self.assertAlmostEqual(row["first_K"], 306.05433330754, places=9)
            self.assertLess(abs(row["total_error_J_K"]), 1e-12)

    def test_isothermal_bulk(self):
        normal = run("rounded", .01)
        uniform = run("rounded", .01, uniform=True)
        self.assertEqual(normal["total_error_J_K"], uniform["total_error_J_K"])
        self.assertEqual(normal["first_K"], normal["first_trial_K"])
        self.assertAlmostEqual(normal["first_trial_K"], uniform["first_trial_K"], places=10)
