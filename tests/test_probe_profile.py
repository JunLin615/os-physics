import unittest

from benchmarks.probe_profile import fit


class TwinHoldout(unittest.TestCase):
    def test_exact_training_misses_coast(self):
        for row in fit()["starts"]:
            self.assertEqual(row["status"], "interior")
            self.assertLess(row["chi2"], 1e-10)
            self.assertAlmostEqual(row["holdout_difference_error_K"], .16297, places=4)
        for row in fit(.4, .2)["starts"]:
            self.assertAlmostEqual(row["auxiliary_J_K"], 3., places=5)
            self.assertLess(abs(row["holdout_difference_error_K"]), 1e-8)

    def test_constant_offset(self):
        for row in fit(drifting=False)["starts"]:
            self.assertAlmostEqual(row["chi2"], 4.1306, places=3)
            self.assertGreater(row["holdout_difference_error_K"], .19)
