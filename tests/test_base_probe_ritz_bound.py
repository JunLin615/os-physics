import unittest

import numpy as np

from benchmarks.base_probe_ritz_clock import allowances, study


class Interpolation(unittest.TestCase):
    def test_initial_force_and_variation(self):
        actual = allowances(np.array([1., 100.]), np.array([-2., 1.]),
                            np.array([[1., 1.], [1., -2.], [1., 0.]]), [1.], .1)
        np.testing.assert_allclose(actual, [[2*.01/8, 6*.2*.01/8]])

    def test_refined_extrema(self):
        coarse, fine = [study(2, per_ms=k) for k in (1, 10)]
        for a, b in zip(coarse["windows"]+[coarse["second_minus_first"]],
                        fine["windows"]+[fine["second_minus_first"]]):
            for left, right in ((a["full"], b["full"]),
                                (a["trials"][0]["reduced_minus_full"],
                                 b["trials"][0]["reduced_minus_full"])):
                margin = left["interpolation_m"]
                self.assertAlmostEqual(margin/right["interpolation_m"], 100.)
                self.assertGreaterEqual(right["min_m"], left["min_m"]-margin)
                self.assertLessEqual(right["max_m"], left["max_m"]+margin)
