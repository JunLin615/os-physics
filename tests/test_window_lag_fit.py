from unittest import TestCase

from benchmarks.window_lag_fit import study
from os_physics.identify import solve


class WindowLagFit(TestCase):
    def test_single_pole(self):
        result = solve(**study())
        self.assertEqual(result["units"], ["s"])
        self.assertAlmostEqual(result["estimates"][0], 2.)
        self.assertAlmostEqual(result["holdout"][0]["error"], 0.)
        self.assertAlmostEqual(result["std"][0], .02296, places=4)

    def test_unmodelled_slow_component(self):
        data = study(.25)
        result = solve(**data)
        self.assertAlmostEqual(result["training"][0]["error"], 0.)
        self.assertGreater(result["holdout"][0]["prediction_z"], 6.)
        data["experiments"][1]["observations"][0]["value"] += 1.
        self.assertAlmostEqual(solve(**data)["estimates"][0], result["estimates"][0])
