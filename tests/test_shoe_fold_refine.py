from fractions import Fraction as F
import unittest

from benchmarks.shoe_fold_refine import FOLD, defect, study


class EnergyDefect(unittest.TestCase):
    def test_exact_threshold(self):
        self.assertEqual(defect(FOLD, 310)["minimum_compressed_J"], "0")
        for sign in (-1, 1):
            dt = FOLD+F(sign, 10**30)
            self.assertEqual(defect(dt, 310)["warm_excluded"], sign < 0)
        self.assertEqual(defect(.2, 300.)["residual_J"], "0")
        self.assertEqual(defect(.2, 301.)["residual_J"], "2")

    def test_first_interval_only(self):
        base = study(1, tolerance=.01)
        fine = study(2, tolerance=.01)
        self.assertTrue(base["false_acceptance"])
        self.assertFalse(fine["false_acceptance"])
        self.assertEqual(base["times_s"][1:], fine["times_s"][2:])
        self.assertGreater(base["aligned_K"][1]-fine["aligned_K"][1], 17.)
        self.assertLess(abs(base["first"]["residual_float_J"]), 1e-8)

    def test_failure(self):
        out = study(1, tolerance=.0001, limit=1)
        self.assertEqual(out["failed_interval"], 0)
        self.assertNotIn("false_acceptance", out)
        with self.assertRaises(ValueError):
            study(0)
