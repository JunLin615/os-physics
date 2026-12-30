from fractions import Fraction as Q
import unittest

from os_physics.contact_range import contact_weights


class Weights(unittest.TestCase):
    def test_constant_and_linear(self):
        # Integral N_A*x = -1/60 and N_B*x = 1/30 with B at x=1.
        for values, expected in (([1]*6, [0, 0, 0, 20, 20, 20]),
                                 ([0, 1, 0, .5, 0, .5], [-1, 2, -1, 8, 4, 8])):
            self.assertEqual(contact_weights(values, depth=0),
                             [(Q(v, 60),)*2 for v in expected])

    def test_split(self):
        weights = contact_weights([-.5, .5, -.5, 0, -.5, 0], depth=1)
        self.assertTrue(all(a == b for a, b in weights))
        self.assertEqual(sum(a for a, b in weights), Q(1, 24))
        self.assertLess(weights[0][1], 0)

    def test_hidden_disk(self):
        from math import pi
        rows = contact_weights([-7, -39, -39, -7, -7, -7], depth=8)
        # Under the radial pressure, E[x]=1/4 and Var[x]=(1/8)^2/6.
        target = (2*(1/16+1/384)-1/4)*pi/64
        self.assertTrue(rows[1][0] < target < rows[1][1] < 0)
        self.assertLess(rows[1][1]-rows[1][0], 1.e-5)

    def test_integrated_imbalance(self):
        from benchmarks.replay_gap_residual import study
        data = study(0, depth=6)["rebalanced"]
        self.assertLess(data["history"][-1]["residual_N"], 1.e-8)
        lo, hi = data["integrated_residual_inf_N"]
        self.assertTrue(.024 < lo <= hi < .026)
