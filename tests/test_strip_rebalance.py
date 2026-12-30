import unittest

import numpy as np

from benchmarks.shoe_strip_rebalance import compare


class Rebalance(unittest.TestCase):
    def test_identity(self):
        r = compare(fine=1)
        for key in ("averaged", "projected"):
            case = r[key]
            self.assertAlmostEqual(case["end_K"], r["original"]["end_K"], delta=1e-17)
            np.testing.assert_allclose(case["force_N"], r["original"]["force_N"], atol=1e-11,
                                       rtol=0.)
            self.assertLessEqual(case["residual_N"], 1e-10)
            self.assertLessEqual(case["heat_error_K"], 1e-16)

    def test_fixed(self):
        r = compare(fixed=True, pair_limit_m=1e-7)
        for key in ("original", "averaged", "projected"):
            case = r[key]
            self.assertTrue(case["pair_exceeded"])
            self.assertLess(abs(case["remap_defect_J"]), 1e-18)
            self.assertLess(abs(case["heat_defect_J"]), 1e-15)
            np.testing.assert_allclose(case["force_N"], r["original"]["force_N"], atol=1e-11,
                                       rtol=0.)
        self.assertLess(r["projected"]["min_start_K"], 0.)
        self.assertLess(r["averaged"]["end_K"], r["projected"]["end_K"])
        self.assertLess(r["projected"]["end_K"], r["original"]["end_K"])
