import unittest
from fractions import Fraction as Q

from benchmarks.layer_ledger import ledger


class ReactionLedger(unittest.TestCase):
    def test_nonsymmetric(self):
        a = dict(K_N_m=[[1, 2], [3, 4]], force_N=[1, 8], u_m=[0, 2],
                 weight=[1, 0], free=[False, True], extension=[1, -.5], reading_N=3)
        b = dict(a, K_N_m=[[1, 3], [3, 4]], force_N=[2, 12], u_m=[0, 3], reading_N=7)
        row = ledger(a, b)
        self.assertEqual(row["terms"], dict(stiffness_N=3, load_N=1, adjoint_residual_N=0,
                                           free_residual_N=0, evaluation_N=0))
        # Inexact transpose solve and inconsistent second state.
        row = ledger(dict(a, extension=[1, -.25]), dict(b, u_m=[0, 4]))
        self.assertEqual(sum(map(Q, row["exact_N"].values())), 4)
        self.assertEqual(row["terms"]["evaluation_N"], -3)
        self.assertEqual(row["terms"]["free_residual_N"], 1)
        self.assertEqual(row["terms"]["adjoint_residual_N"], 2)

    def test_moving_clamp(self):
        a = dict(K_N_m=[[1]], force_N=[1], u_m=[1], weight=[1],
                 free=[False], extension=[1], reading_N=0)
        with self.assertRaises(ValueError):
            ledger(a, a)
