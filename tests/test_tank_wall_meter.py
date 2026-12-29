import unittest

import numpy as np

from benchmarks.tank_wall_meter import case
from os_physics.tank_scale import _wall_residual, solve


class WallMeter(unittest.TestCase):
    def test_independent_calibration(self):
        data, truth = case()
        data["holdout"]["wall_K"] = [300.]*16
        fit = solve(**data)
        self.assertEqual(fit["rank"], 17)
        self.assertEqual(fit["status"], "fitted")
        self.assertGreater(fit["holdout"]["wall_rmse_K"], 5.)
        self.assertAlmostEqual(fit["profiled_zero_W"], .16)
        self.assertAlmostEqual(fit["holdout"]["heat"]["total_exported_J"], truth[-1, 3])
        self.assertAlmostEqual(fit["wall_share"][-1][6], .1875)
        self.assertEqual(len(fit["power_residual_sigma"]), 5)
        self.assertEqual(len(fit["wall_power_residual_sigma"]), 3)
        self.assertEqual(fit["effective_observations"], 71)

    def test_wrong_shape(self):
        data, _ = case(extra_knot=False)
        fit = solve(**data)
        self.assertGreater(fit["wall_power_chi_square"], 200.)
        self.assertGreater(fit["chi_square"], fit["wall_power_chi_square"])

    def test_product_derivative(self):
        x = np.log([1.]*7+[.7, .9, .1, .2])
        def evaluate(p):
            return _wall_residual(p, 9, np.array([0., 8.]), np.array([[1., 0.], [.6, .4]]),
                                  np.array([[0., 1.], [.8, .2]]), np.array([0., 1.]), np.array([.1, .02]))
        r, j = evaluate(x)
        self.assertAlmostEqual(r[1], (8*.78*.12-1)/.02)
        for i in range(7, 11):
            step = np.eye(11)[i]*1e-5
            numerical = (evaluate(x+step)[0]-evaluate(x-step)[0])/2e-5
            np.testing.assert_allclose(numerical, j[:, i], atol=1e-8)

    def test_invalid(self):
        data, _ = case()
        fit = data["efficiency_fit"]
        for bad in ([[0, 0, 0, 0]], [[2, 16, 2, .01]], [[2, 0, np.nan, .01]]):
            fit["wall_readings"] = bad
            with self.assertRaisesRegex(ValueError, "wall_readings"):
                solve(**data)
        fit.pop("wall_weights")
        fit["wall_readings"] = []
        with self.assertRaisesRegex(ValueError, "wall_weights"):
            solve(**data)
