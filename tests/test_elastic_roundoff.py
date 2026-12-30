from fractions import Fraction as Q
import unittest

import numpy as np

from os_physics.elastic_roundoff import decompose


class Roundoff(unittest.TestCase):
    def test_cancellation(self):
        # A soft coordinate amplifies equal and opposite assembly and
        # solve errors. Neither may be inferred from the total error.
        h = Q(1,2**80)
        a = [[1, 1], [1, 1+h]]
        k = [[1., 1.], [1., 1.]]
        out = decompose(a, [0, h], k, [0, h], [-1, 1])
        self.assertEqual(out["error_m"], (0, 0))
        self.assertEqual(out["displacement_terms_m"]["stiffness"], (-1, 1))
        self.assertEqual(out["displacement_terms_m"]["solve"], (1, -1))

    def test_binary_load(self):
        out = decompose([[3]], [Q(3,10)], np.array([[3]]), [.3], [.1])
        self.assertEqual(out["error_m"], (Q(.1)-Q(1,10),))
        self.assertEqual(out["force_terms_N"]["load"], (Q(.3)-Q(3,10),))
        self.assertGreater(out["force_terms_N"]["solve"][0], 0)

    def test_reject(self):
        for matrix in ([[1, 2],[0, 1]], [[1, 2],[2, 1]], [[0, 0],[0, 0]], [[1]], [[1,0],[0,np.inf]]):
            with self.assertRaises(ValueError):
                decompose(matrix, [0,0], np.eye(2), [0,0], [0,0])

    def test_upper_bank(self):
        from os_physics.elastic_roundoff import split_upper_solve
        # U.T U = [[4,2],[2,5]], X p = [1,1], u = [2,1].
        for lower in (2, 7):
            out = split_upper_solve(np.eye(2), [[5,2],[lower,6]], [[2,1],[np.nan,2]],
                                    np.eye(2), [1,1], [5,8], [2,1])
            self.assertEqual(out["force_terms_N"], dict(
                triangle=(0,2*(lower-2)), factor=(2,1), columns=(1,-1), product=(4,2)))
            self.assertEqual(out["displacement_terms_m"],out["force_terms_N"])

    def test_upper_shapes(self):
        from os_physics.elastic_roundoff import split_upper_solve
        for factor in ([[0]], [[np.inf]], [[1,2]]):
            with self.assertRaises(ValueError):
                split_upper_solve([[1]], [[1]], factor, [[1]], [1], [1], [1])
        with self.assertRaises(ValueError):
            split_upper_solve([[1]], [[1]], [[1]], [[1]], [1,2], [1], [1])
