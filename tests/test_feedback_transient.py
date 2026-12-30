import unittest

import numpy as np

from benchmarks.feedback_transient import path, candidates, study


class OpticalDynamics(unittest.TestCase):
    def test_stationary(self):
        pair = candidates(.25, 600)[0][0]
        row = path(pair, .25, 0., .002, "Radau")
        np.testing.assert_allclose(row["final_K"], row["initial_K"], rtol=0., atol=1.e-10)
        self.assertAlmostEqual(row["absorbed_J"], .002*(pair[0]-300)/60, places=14)
        self.assertAlmostEqual(row["bath_J"], row["absorbed_J"], places=14)

    def test_opposite_perturbations(self):
        pair = candidates(.25, 600)[0][1]
        for d in (-.001, .001):
            a, b = [path(pair, .25, d, .04, method) for method in ("Radau", "DOP853")]
            np.testing.assert_allclose(a["final_K"], b["final_K"], rtol=0., atol=1e-6)
            self.assertGreater((a["final_K"][0]-pair[0])/d, 2.)
            self.assertLess(abs(a["imbalance_J"]), 1e-13)
            self.assertGreater(abs(a["stored_J"]), 1e-7)

    def test_unresolved(self):
        rows = study(increment_K=100.)["rows"]
        self.assertEqual(len(rows), 6)
        self.assertTrue(all("unresolved" in r for r in rows))
