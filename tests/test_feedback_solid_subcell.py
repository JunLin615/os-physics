import unittest

import numpy as np

from benchmarks.feedback_solid_subcell import kernel, mean_state, operators, study


class Subcells(unittest.TestCase):
    def test_average_identity_and_slope(self):
        A, H = operators(3, 128, 3)
        np.testing.assert_allclose(A @ H, kernel(3, 128), atol=1e-12)
        slope = mean_state(A, H, 17.45)["slope_W_K"]
        a, b = [mean_state(A, H, x)["watts"] for x in (17.4499, 17.4501)]
        self.assertAlmostEqual((b-a)/.0002, slope, delta=1e-6)
        with self.assertRaises(ValueError):
            operators(3, 128, 0)

    def test_fold_and_failed_restarts(self):
        coarse, fine = study(8, 1024, (1, 2))["rows"]
        self.assertGreater(coarse["turn"]["watts"], 3.995)
        self.assertLess(fine["turn"]["watts"], 3.995)
        self.assertEqual(len(coarse["trials"]), 2)
        for row in coarse["trials"]:
            self.assertAlmostEqual(row["mean_K"], row["seed_mean_K"], delta=1e-7)
        for row in fine["trials"]:
            self.assertGreater(row["frozen_shift_W"], .0007)
            self.assertIn("unresolved", row)
