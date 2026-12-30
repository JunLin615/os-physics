from fractions import Fraction as F
import unittest

from benchmarks.panel_many import optimize
from benchmarks.panel_sample_design import energy_boundary


class EnergyDual(unittest.TestCase):
    def test_primal_dual_equality_and_complementarity(self):
        rows = [([1, -2], -3), ([-1, -1], -2), ([1, 0], 8)]
        x, dual = optimize(rows, 128, with_dual=True)
        self.assertEqual(x, optimize(rows, 128))
        self.assertEqual(x[-1], F(5, 3))
        self.assertEqual(dual, {0: F(1, 3), 1: F(1, 3)})
        self.assertEqual(x[-1], -sum(rows[i][1]*w for i, w in dual.items()))

    def test_support_survives_active_set_change(self):
        fixed = [([1, 0], 1), ([-1, 0], -1)]
        def fit(x, e):
            lines = [[[(2+e, 0), (e, 4)]], [[(4+e, 0), (e, 1)]]]
            return energy_boundary(fixed, [[[x, 0]], [[0, 0]]], lines, [.1])

        r = fit(5, 0)
        self.assertEqual(r["support"]["by_time"], [dict(time_s=.1, penalty_per_K=[2., 2.])])
        self.assertEqual(fit(5, .5)["root_J_half"], [2., 2.])
        self.assertGreater(fit(5, 1.5)["root_J_half"][0], 3-2*1.5)
        self.assertEqual(fit(7, 0)["support"]["by_time"], [dict(time_s=.1, penalty_per_K=[1., 1.])])
