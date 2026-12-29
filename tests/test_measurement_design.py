import unittest

import numpy as np

from benchmarks.window_design import case
from os_physics.identify import solve


class Design(unittest.TestCase):
    def test_duplicate_and_correlation(self):
        result = solve(**case())
        self.assertEqual(result["rank"], 1)
        self.assertIsNone(result["forecast_covariance"])
        designs = result["designs"]
        self.assertEqual(designs["repeat"]["rank"], 1)
        self.assertIsNone(designs["repeat"]["forecast_covariance"])
        for key, multiplier in (("thickness", 1.), ("pair", .5), ("correlated", .95)):
            covariance = np.array(designs[key]["forecast_covariance"])
            self.assertAlmostEqual(covariance[0, 0]*1e18, 160**2*(1+multiplier), places=4)
            self.assertAlmostEqual(covariance[2, 2]*1e18, 16*multiplier, places=5)

    def test_shared_zero_between_training_and_proposal(self):
        data = case()
        data["experiments"][0]["observations"][0]["shared"] = {"zero": 1e-9}
        data["designs"][1]["rows"][0]["shared"] = {"zero": 4e-9}
        # The common zero cancels from path minus one quarter thickness.
        cov = np.array(solve(**data)["designs"]["thickness"]["forecast_covariance"])
        self.assertAlmostEqual(cov[0, 0]*1e18, 2*160**2, places=4)
        self.assertAlmostEqual(cov[1, 2]*1e18, 4., places=5)

    def test_no_forecasts(self):
        data = case()
        del data["forecasts"]
        with self.assertRaisesRegex(ValueError, "requires forecasts"):
            solve(**data)
