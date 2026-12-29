import unittest
from unittest.mock import patch

import numpy as np

from benchmarks import skew_conduction as skew


class Skew(unittest.TestCase):
    def test_p2_exact_load_recovers_quadratic_when_uniform_across_top(self):
        with patch.object(skew,"B",0.):
            s = skew.model(2)["structure"]
            _, expected, _ = skew.exact(np.array(s["nodes_m"]))
            np.testing.assert_allclose(skew.exact_load_solution(s), expected, atol=1e-16, rtol=0)

    def test_reversal_and_distinct_error_terms(self):
        coarse = skew.compare(1,1)
        fine = skew.compare(2,2)
        self.assertLess(coarse["slope_ppm"],0)
        self.assertLess(abs(coarse["balance_W"]),1e-10)
        self.assertAlmostEqual(fine["exact_ppm"],150)
        self.assertLess(fine["conduction_error_ppm"],-10)
        self.assertLess(fine["interpolation_error_ppm"],-3)
        self.assertGreater(fine["solid_error_ppm"],1)
        self.assertLess(fine["max_node_error_K"],coarse["max_node_error_K"])
        self.assertLess(fine["max_vertex_error_nm"],200)
