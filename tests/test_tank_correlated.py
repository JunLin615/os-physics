import unittest

import numpy as np

from benchmarks.tank_wall_meter import case
from os_physics.tank_scale import _meter_root, solve


class PowerCorrelation(unittest.TestCase):
    def test_common_zero_noise(self):
        data, _ = case()
        base = solve(**data)
        fit = data["efficiency_fit"]
        rows = fit["readings"]+fit["wall_readings"]
        sigma = np.array([r[3] for r in rows])
        common = np.zeros(len(rows))
        common[:len(fit["readings"])] = .03
        cov = np.diag(sigma**2)+np.outer(common, common)
        std = np.sqrt(np.diag(cov))
        for row, value in zip(rows, std):
            row[3] = value
        fit["power_correlation"] = cov/np.outer(std,std)
        new = solve(**data)
        # Noise in the profiled intercept direction only inflates its variance.
        self.assertAlmostEqual(new["zero_std_W"]**2, base["zero_std_W"]**2+.03**2, places=9)
        np.testing.assert_allclose(new["log_covariance"], base["log_covariance"], atol=1e-10)
        self.assertAlmostEqual(new["profiled_zero_W"], .16)

    def test_direct_gls(self):
        data, _ = case(extra_knot=False)
        fit = data["efficiency_fit"]
        rows = fit["readings"]+fit["wall_readings"]
        sigma = np.array([r[3] for r in rows])
        c = .25*np.eye(len(rows))+.75
        fit["power_correlation"] = c
        result = solve(**data)
        self.assertEqual(result["status"], "fitted")
        runs = data["training"]+[data["holdout"]]
        prediction = []
        indicator = np.zeros(len(rows))
        indicator[:len(fit["readings"])] = 1.
        for total, (i,t,_,_) in zip(indicator, rows):
            p = runs[i]["heater_W"][t]*result["efficiency"][i][t]
            prediction.append(p if total else p*result["wall_share"][i][t])
        residual = np.array(prediction)-np.array([r[2] for r in rows])
        precision = np.linalg.inv(c*np.outer(sigma,sigma))
        zero = -(indicator@precision@residual)/(indicator@precision@indicator)
        self.assertAlmostEqual(result["profiled_zero_W"], zero)
        residual += zero*indicator
        self.assertAlmostEqual(result["joint_power_chi_square"], residual@precision@residual)
        self.assertAlmostEqual(result["joint_power_chi_square"],
                               result["power_chi_square"]+result["wall_power_chi_square"])

    def test_invalid(self):
        for c in (np.ones((2,2)), np.eye(3), [[1,0],[.1,1]], [[1,0],[0,2]]):
            with self.assertRaisesRegex(ValueError, "power_correlation"):
                _meter_root(c, 2)
