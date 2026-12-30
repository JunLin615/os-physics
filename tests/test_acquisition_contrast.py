import unittest

import numpy as np

from benchmarks.sensor_csv import logs
from os_physics.modal_design import solve


class LogContrast(unittest.TestCase):
    def test_interpolating_decay(self):
        case = logs(1.)
        case["ringdown"]["windows_s"] = case["ringdown"]["windows_s"][:2]
        case["window_correlation"] = [[1., .9], [.9, 1.]]
        case["sensor_logs"]["x"]["uncertainty"] = dict(
            zero_std_raw=5e7, sample_std_raw=1., relative_gain_std=.001, clock_std_s=.0001)
        row = solve(**case)["layouts"]["pair"]["fit"]["channels"]["x"]
        self.assertLess(max(row["combined_error_std_m"]), 1e-14)
        np.testing.assert_allclose(row["combined_prediction_std_m"], .05, rtol=1e-9)

    def test_untrained_independent_log(self):
        case = logs(1.)
        case["sensor_logs"]["sum"] = dict(case["sensor_logs"]["x"],
                                          uncertainty=dict(zero_std_raw=3.))
        row = solve(**case)["layouts"]["pair"]["fit"]["channels"]["sum"]
        np.testing.assert_allclose(row["combined_error_std_m"], np.hypot(row["error_std_m"], 3e-9))
