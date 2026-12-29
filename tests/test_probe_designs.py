import unittest

from benchmarks.probe_designs import plan
from os_physics.identify import solve


class ProbeDesign(unittest.TestCase):
    def test_scalar_conditioning(self):
        case = plan()
        result = solve(**case)
        cov = result["forecast_covariance"]
        self.assertAlmostEqual(cov[-1][-1], result["holdout"][-1]["parameter_std"]**2)
        for candidate in case["designs"]:
            row, = candidate["rows"]
            i = row["index"]
            expected = cov[-1][-1]-cov[-1][i]**2/(cov[i][i]+row["sigma"]**2)
            actual = result["designs"][candidate["name"]]["forecast_covariance"]
            self.assertAlmostEqual(actual[-1][-1], expected, places=10)
