import unittest
import numpy as np
from benchmarks.mounted import build, compare


class Mounted(unittest.TestCase):
    def test_footprint_and_cooling(self):
        case = build(1, "outer", .5, 2)
        load = np.array([row["extra_power_W"] for row in case["steps"]])
        np.testing.assert_allclose(load.sum(axis=1), [0, .25, .5, .25, 0])
        np.testing.assert_allclose(load[2] @ case["structure"]["nodes_m"] / .5,
                                   [.04*2/3, .01, .005])
        result = compare(case)
        self.assertEqual(result["samples"], 15)
        self.assertGreater(result["hot"]["sliding"], 0)
        self.assertAlmostEqual(result["cooled"]["peak_K"], 300)
        self.assertLess(abs(result["hot"]["balance_W"]), 1e-10)

    def test_dark_reference(self):
        result = compare(build(1, "inner", 0))
        self.assertLess(abs(result["hot"]["tilt_y_rad"]), 1e-12)
        self.assertLess(result["hot"]["residual_pv_m"], 1e-12)
