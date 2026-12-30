import unittest

import numpy as np

from benchmarks.feedback_solid_joint import joint


class Joint(unittest.TestCase):
    def test_common_nodes(self):
        result = joint(n=2, depth=1, starts=(), duration=1e-6)
        for comparison in result["comparisons"]:
            self.assertIn("selection_unresolved", comparison)
            self.assertEqual(comparison["counts"], [6, 6, 12, 12])
            self.assertEqual(len(comparison["common_nodes_m"]), 6)
            self.assertEqual(comparison["same_time_grid"], [False, False])
            d = {k: np.array(v) for k, v in comparison["differences_K"].items()}
            np.testing.assert_allclose(d["depth_coarse"]+d["time_fine"], d["joint"])
            np.testing.assert_allclose(d["interaction"], d["depth_fine"]-d["depth_coarse"])
        a, b = result["comparisons"]
        self.assertAlmostEqual(a["max_abs_K"]["joint"], b["max_abs_K"]["joint"])

    def test_failed_trials(self):
        result = joint(n=2, depth=1, starts=(), tolerance=1e-16, levels=0)
        for comparison in result["comparisons"]:
            self.assertIn("unresolved", comparison)
        for run in result["runs"]:
            self.assertTrue(run["paths"][0]["attempts"])
