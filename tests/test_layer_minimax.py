from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.layer_minimax import minimax


class JointTolerance(unittest.TestCase):
    def run_case(self, costs):
        matrix = np.array([[Q(1), Q(1)]])
        return minimax(matrix, np.array([Q(1)]), costs)

    def test_balance(self):
        for scale in (Q(1), Q(10**9), Q(1, 10)):
            tolerance, delta, weights = self.run_case([[scale, Q()], [Q(), -2*scale]])
            self.assertEqual(tolerance, 2*scale/3)
            self.assertEqual(delta.tolist(), [tolerance, -tolerance])
            self.assertEqual(weights.tolist(), [Q(2, 3), Q(1, 3)])

    def test_boundary(self):
        tolerance, delta, _ = self.run_case([[Q(1), Q(2)], [Q(), Q(-1)]])
        self.assertEqual(tolerance, Q(1))
        self.assertEqual(delta.tolist(), [Q(1), Q()])

    def test_exact_zero(self):
        tolerance, _, _ = self.run_case([[Q(-1), Q(3)], [Q(2), Q(-6)]])
        self.assertEqual(tolerance, Q())
