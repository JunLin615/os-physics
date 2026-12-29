import unittest

import numpy as np

from benchmarks.tank_mismatch import challenge, evaluate


class TankMismatch(unittest.TestCase):
    def test_invisible_to_training(self):
        base, original = challenge(0., 0.)
        altered, shifted = challenge()
        self.assertEqual(base["training"], altered["training"])
        self.assertEqual(base["efficiency_fit"], altered["efficiency_fit"])
        self.assertAlmostEqual(original[-1, 3]-shifted[-1, 3], 1.4572083, places=6)
        self.assertGreater(np.max(abs(original[:, 1]-shifted[:, 1])), .02)

    def test_intermediate_reading(self):
        row = evaluate(meter=True)
        self.assertAlmostEqual(row["power_chi_square"], 96., places=5)
        fitted = evaluate(meter=True, flexible=True)
        self.assertLess(fitted["chi_square"], 1e-10)
        self.assertGreater(fitted["wall_rmse_K"], .04)
        self.assertAlmostEqual(fitted["error_J"], .15690632, places=5)

    def test_missing_knot(self):
        row = evaluate(flexible=True)
        self.assertEqual(row["status"], "unresolved")
        self.assertEqual(row["rank"], row["parameters"]-1)
        self.assertNotIn("error_J", row)

    def test_domain(self):
        with self.assertRaises(ValueError):
            challenge(share_peak=1.)
