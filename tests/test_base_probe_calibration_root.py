import unittest

import numpy as np

from benchmarks.base_probe_calibration_root import example, study


class DelayRoot(unittest.TestCase):
    def test_coarse_and_fine_monotonicity(self):
        self.assertFalse(study(1)["unique"])
        with self.assertRaises(ValueError):
            study(0)
        result = study(32, check=True)
        self.assertTrue(result["unique"])
        self.assertGreater(result["slope_lower_um2_s"], 1.e5)
        self.assertLess(result["delay_s"][0], -.000233292796643)
        self.assertGreater(result["delay_s"][1], -.000233292796643)
        residuals = np.array(result["native_residuals_um"])
        self.assertLess(abs(residuals[:, :2]).max(), 1.e-9)
        lower, upper = result["third_residual_um"]
        self.assertTrue(np.all((lower < residuals[:, 2]) & (residuals[:, 2] < upper)))
        self.assertGreater(lower, 6.76)

    def test_disjoint_calibrations(self):
        tables = [np.asarray(example(0., .5, j)["relative_probes"]["side"]
                             ["response_uv"]["values"]) for j in (0, 2)]
        self.assertEqual(np.sum(tables[0]*tables[1]), 0.)
        for t in tables:
            self.assertEqual(t.sum(), 1.)

    def test_lag_interval_including_nominal_root(self):
        from benchmarks.base_probe_calibration_lag import band, MPIntervalContext

        ctx = MPIntervalContext()
        ctx.dps = 32
        result = band(ctx, ctx.mpf([90, 110])/1000000, 32)
        self.assertTrue(result["resolved"])
        low, high = result["delay_s"]
        self.assertLess(low, -.000233293)
        self.assertGreater(high, -.000233293)
        self.assertGreater(result["third_residual_um"][0], 4.)
