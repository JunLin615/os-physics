import unittest

from benchmarks.feedback_solid_source import kernel, state, study
from benchmarks.feedback_solid_subcell import mean_state, operators


class Source(unittest.TestCase):
    def test_projected_mean_and_slope(self):
        A, H = operators(3, 128, 2)
        K = H @ A
        p = state(K, 17.45)
        ref = mean_state(A, H, 17.45)
        self.assertAlmostEqual(p["incident_W"], ref["watts"], places=10)
        self.assertAlmostEqual(p["slope_W_K"], ref["slope_W_K"], places=9)
        fine = kernel(6, 128)
        a, b = [state(fine, x)["incident_W"] for x in (17.4499, 17.4501)]
        self.assertAlmostEqual((b-a)/.0002, state(fine, 17.45)["slope_W_K"], delta=1e-6)

    def test_pair_and_hot_root(self):
        coarse, half, full = study(4)["rows"]
        self.assertLess(coarse["turn"]["incident_W"], 3.995)
        self.assertGreater(half["turn"]["incident_W"], 3.995)
        self.assertIn("unresolved", coarse["trials"][0])
        for row in [coarse["trials"][-1], *half["trials"], *full["trials"]]:
            self.assertNotIn("unresolved", row)
            self.assertLess(row["fixed_residual_K"], 1e-8)
            self.assertLess(row["parent_balance"], 1e-12)
        self.assertGreater(full["trials"][-1]["max_redistributed_fraction"], .05)
        for trial, T in zip(full["trials"], [317.48360, 317.59226, 324.18534], strict=True):
            self.assertAlmostEqual(trial["mean_K"], T, delta=1e-5)
        with self.assertRaises(ValueError):
            study(2, fractions=[1.1])
