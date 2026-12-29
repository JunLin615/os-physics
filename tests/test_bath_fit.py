import unittest

import numpy as np

from benchmarks.bath_fit import study
from os_physics.identify import solve


class FitTests(unittest.TestCase):
    def test_separation_and_time_error(self):
        coarse = solve(**study(2))
        fine = solve(**study(32))
        for row in (coarse, fine):
            self.assertEqual(row["rank"], 4)
            np.testing.assert_allclose(row["estimates"], [24000,12000,2e12,5e11], rtol=1e-6)
            self.assertEqual([item["unit"] for item in row["holdout"]], ["m"]*2 + ["K"]*4)
        self.assertGreater(coarse["holdout_chi_square"], 100)
        self.assertLess(fine["holdout_chi_square"], 1)
        self.assertAlmostEqual(fine["holdout"][-1]["error"], .01817971, places=6)

    def test_rank_and_binding_roles(self):
        case = study(2)
        case["experiments"][1]["holdout"] = True
        self.assertEqual(solve(**case)["rank"], 3)
        case["experiments"][1]["bindings"]["structure/foundations/0/tangent_N_m3"] = "normal"
        with self.assertRaisesRegex(ValueError, "physical role"):
            solve(**case)
