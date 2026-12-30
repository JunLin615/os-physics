import unittest

import numpy as np

from benchmarks.fin_repeat import components, shared


class Repeat(unittest.TestCase):
    def test_decomposition(self):
        x = np.array([[1., 2., 5.], [6., 10., 3.]])
        report = components(x)
        keys = ("mean_K", "common_time_rms_K", "channel_rms_K", "interaction_rms_K")
        self.assertAlmostEqual(sum(report[k]**2 for k in keys), report["rmse_K"]**2)
        self.assertAlmostEqual(components(x+50)["interaction_rms_K"], report["interaction_rms_K"])
        with self.assertRaises(ValueError):
            components(np.array([[float("nan")]]))

    def test_common_prediction_floor(self):
        a = np.arange(24.).reshape(4, 6)
        b = a+np.arange(6)
        rows = shared(a, b, dict(center=(a+b)/2, base=a))
        floor = rows["shared_floor_K"]
        self.assertAlmostEqual(rows["models"]["center"]["both_rmse_K"], floor)
        for result in rows["models"].values():
            self.assertAlmostEqual(result["both_rmse_K"]**2,
                                   floor**2+result["midpoint"]["rmse_K"]**2)
        with self.assertRaises(ValueError):
            shared(a, b[:1], {})
