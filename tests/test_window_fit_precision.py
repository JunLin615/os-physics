import unittest

import numpy as np

from benchmarks.sensor_reconstruction import study as sensor
from benchmarks.window_fit_precision import study
from os_physics.modal_design import solve


class FitPrecision(unittest.TestCase):
    def test_conditioned_holdout(self):
        case = study(bits=53, offset_m=1.)
        self.assertLess(case["max_sum_difference_m"], 1.e-19)
        self.assertLess(case["max_std_difference_m"], 1.e-27)
        self.assertAlmostEqual(case["residual_squared"]/case["reference"]["residual_squared"],
                               1., delta=.001)

    def test_restore_independent_origins(self):
        data = sensor()
        data["fit_baseline"] = "linear"
        mid = np.mean(data["ringdown"]["windows_s"], axis=1)
        for axis, zero in [("x", 1.), ("y", -1.)]:
            data["readings_m"][axis] = (zero+mid*1.e-5+data["readings_m"][axis]).tolist()
        original = list(data["readings_m"]["y"])
        output = solve(**data)["layouts"]["pair"]["fit"]["channels"]
        for axis, origin in [("x", 1.+1.e-9), ("y", -1.-2.e-9)]:
            self.assertAlmostEqual(output[axis]["zero_at_release_m"], origin, delta=1.e-14)
            self.assertAlmostEqual(output[axis]["drift_m_s"], 1.e-5, delta=1.e-13)
        self.assertEqual(original, data["readings_m"]["y"])
