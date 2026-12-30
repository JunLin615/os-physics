import unittest

from benchmarks.feedback_solid_moving_quadrature import search, study


class MovingQuadrature(unittest.TestCase):
    def test_reclip_at_fixed_watts(self):
        original, finer = study(targets=(3, 4), rises=(7., 13.))["targets"]
        for trial in original["trials"]:
            self.assertLess(trial["frozen_residual_W"], 1e-9)
            self.assertLess(abs(trial["peak_shift_K"]), 1e-7)
        low, warm = finer["trials"]
        self.assertAlmostEqual(low["peak_shift_K"], -1.301e-6, delta=1e-8)
        self.assertLess(warm["extension_error_K"], 1e-9)
        self.assertLess(warm["frozen_shift_W"], -3e-5)
        self.assertGreater(warm["frozen_residual_W"], 2e-5)
        self.assertTrue("unresolved" in warm or "candidate" in warm)

    def test_unusable_seed(self):
        bad = search(4, 2, 3, 3.4777366, (), nodal_seeds=[[300.]])
        self.assertIn("unresolved", bad["trials"][0])
        self.assertIn("unresolved", study(targets=(4,), rises=())["targets"][0])
