import unittest

import numpy as np

from benchmarks.window_fit import case
from os_physics.identify import solve


class WindowFit(unittest.TestCase):
    def test_ambiguity_and_ambient_change(self):
        single = solve(**case(False))
        self.assertEqual(single["rank"], 1)
        self.assertGreater(single["holdout"][0]["unresolved_mixed_sensitivity"], 1e-5)
        self.assertLess(single["forecasts"][1]["unresolved_mixed_sensitivity"], 1e-12)
        r = solve(**case())
        np.testing.assert_allclose(r["estimates"], [-8e-6, 2e-5])
        # k_eff = path/(thickness*rise), alpha = length change/(thickness*rise)
        # and dn/dT = k_eff - alpha/2.
        transform = np.array([[1., -.5], [0., 1.]])/.04
        covariance = transform @ np.diag([1e-18, 16e-18]) @ transform.T
        np.testing.assert_allclose(r["covariance"], covariance)
        self.assertLess(r["forecasts"][0]["predicted"], 0.)
        self.assertAlmostEqual(r["forecasts"][1]["predicted"]*1e6, 16.)
        self.assertAlmostEqual(r["forecasts"][1]["parameter_std"]*1e6, .2)
        held = r["holdout"][0]
        self.assertAlmostEqual(held["predicted"]*1e6, -19.2)
        self.assertAlmostEqual(held["prediction_std"]*1e6, np.sqrt(.2**2+2*.16**2))

    def test_distinct_physical_roles(self):
        data = case()
        data["experiments"][0]["bindings"]["dn_per_K"] = "expansion"
        with self.assertRaisesRegex(ValueError, "inconsistent physical role"):
            solve(**data)
