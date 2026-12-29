import unittest

import numpy as np

from benchmarks.pressure_fit import case
from os_physics.identify import solve


class PressureFit(unittest.TestCase):
    def test_holdouts_and_pressure_covariance(self):
        paths = solve(**case(False))
        self.assertEqual(paths["rank"], 2)
        self.assertIsNone(paths["std"])
        np.testing.assert_allclose([r["error"]*1e9 for r in paths["holdout"]],
                                   [-48., 0., -320/7], atol=1e-6)
        self.assertLess(paths["holdout"][1]["unresolved_mixed_sensitivity"], 1e-14)
        result = solve(**case())
        self.assertEqual(result["rank"], 3)
        np.testing.assert_allclose(result["estimates"], [-8e-6, 2e-5, 1e-11])
        # Scale columns to natural units before inverting the measurement derivative.
        scales = np.array([1e-5, 1e-5, 1e-11])
        jac = .04*np.array([[1., .5, 0.], [0., 1., 0.], [1., 70e9*1e-11/3, 70e9*2e-5/3]])
        inverse = scales[:, None]*np.linalg.inv(jac*scales)
        cov = inverse @ np.diag([1., 16., 1.]) @ inverse.T*1e-18
        np.testing.assert_allclose(result["covariance"], cov, rtol=1e-6)
        self.assertLess(result["holdout_chi_square"], 1e-12)
        self.assertAlmostEqual(result["holdout"][2]["prediction_std"]*1e9, 1.27453695)

    def test_pressure_domain_and_auxiliary_readings(self):
        data = case()
        run = data["experiments"][1]
        run["model"]["pressure_optic"]["range_Pa"] = [-1e6, 1e6]
        with self.assertRaisesRegex(ValueError, "pressure_optic range"):
            solve(**data)
        data = case()
        locked = data["experiments"][1]
        data["forecasts"] = [dict(name="loads", model=locked["model"], bindings=locked["bindings"],
                                  readings=[dict(path="samples/0/mean_pressure_Pa"),
                                            dict(path="samples/0/pressure_path_m")])]
        pressure, path = solve(**data)["forecasts"]
        self.assertEqual(pressure["unit"], "Pa")
        self.assertAlmostEqual(pressure["predicted"]/1e6, 14/3)
        self.assertAlmostEqual(path["predicted"]*1e9, 560/3)
