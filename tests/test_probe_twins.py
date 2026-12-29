import unittest

import numpy as np

from benchmarks.probe_twins import compare, experiment
from os_physics.identify import solve


class ProbeTwins(unittest.TestCase):
    def test_two_full_rank_solutions(self):
        large, small = compare()
        for row in (large, small):
            self.assertEqual(row["rank"], 3)
            self.assertLess(row["chi_square"], 1e-10)
        C, G, L = large["estimates"]
        np.testing.assert_allclose(small["estimates"], [2*L/G, 2*L/C, L], rtol=1e-6)
        self.assertLess(max(map(abs, large["holdout_K"])), 1e-7)
        self.assertLess(small["holdout_K"][1], -.3)

    def test_second_coupon_separates(self):
        data = experiment()
        data["experiments"][2]["holdout"] = False
        fit = solve(**data)
        np.testing.assert_allclose(fit["estimates"], [.4, .2, .01], rtol=1e-6)
        self.assertLess(max(abs(row["error"]) for row in fit["holdout"]), 1e-7)
