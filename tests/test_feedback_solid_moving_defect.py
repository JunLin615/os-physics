import unittest

import numpy as np

from benchmarks.feedback_solid_moving_defect import audit, split


class MovingDefect(unittest.TestCase):
    def test_quadratic_and_imperfect_endpoint(self):
        row = split(lambda x: x*x-4, np.array([1.]), np.array([2.1]), .125)
        self.assertAlmostEqual(row["linear_K"], 1.5)
        self.assertAlmostEqual(row["nonlinear_K"], -1.21/2)
        self.assertAlmostEqual(row["solve_norm_K"], .41/2)
        self.assertLess(row["closure_K"], 1e-14)

    def test_missing_endpoint(self):
        row = split(lambda x: x, np.array([1.]), None, .125)
        self.assertEqual(row["linear_K"], -1.)
        self.assertNotIn("shift_K", row)

    def test_warm_pair(self):
        low, high = audit(rises=(13., 13.8))["trials"]
        for trial, shift, remainder in ((low, .030126, .011463), (high, -.031074, -.012029)):
            coarse, fine = trial["split"]
            self.assertAlmostEqual(fine["shift_K"], shift, delta=2e-6)
            self.assertAlmostEqual(fine["nonlinear_K"], remainder, delta=2e-6)
            self.assertLess(abs(coarse["linear_K"]-fine["linear_K"]), 1e-6)
            self.assertLess(fine["solve_norm_K"], 1e-8)
            self.assertLess(fine["closure_K"], 1e-12)
