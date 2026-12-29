import unittest

import numpy as np

from benchmarks.forecast import case
from benchmarks.storage_fit import study
from os_physics.identify import solve


class Forecast(unittest.TestCase):
    def test_paired_temperature_covariance(self):
        data = case()
        r = solve(**data)
        rows = r["forecasts"]
        np.testing.assert_allclose([row["predicted"] for row in rows], [303., 303.])
        # Differentiate both design heat balances with respect to the two conductances.
        jac = np.array([[-1., 0.], [-1., 1.]])
        cov = jac @ r["covariance"] @ jac.T
        np.testing.assert_allclose(r["forecast_covariance"], cov)
        np.testing.assert_allclose([row["parameter_std"] for row in rows], np.sqrt(cov.diagonal()))
        del data["forecasts"]
        baseline = solve(**data)
        for key in ("estimates", "rank", "covariance", "holdout_chi_square"):
            self.assertEqual(baseline[key], r[key])

    def test_null_and_invalid_readout(self):
        data = case()
        data["experiments"][1]["holdout"] = True
        r = solve(**data, diagnose_null=True)
        self.assertIsNone(r["forecast_covariance"])
        self.assertGreater(r["forecasts"][0]["unresolved_log_sensitivity"], 0.)
        data["forecasts"][0]["readings"][0]["sigma"] = .1
        with self.assertRaisesRegex(ValueError, "just path or weights"):
            solve(**data)

    def test_shared_noise_does_not_replace_slope_scales(self):
        data = study()
        data["experiments"][0]["observations"][0]["shared"] = {"calorimeter": .01}
        result = solve(**data)
        self.assertEqual(result["slope_scales"], data["slope_scales"])
