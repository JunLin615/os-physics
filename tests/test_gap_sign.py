from fractions import Fraction as Q
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.replay_gap_coupled import _defect, _check, refine


class Sign(unittest.TestCase):
    def test_inverse_orientation_and_cancellation(self):
        a = Q(2**80+1, 2**80)
        defect, norm = _defect([{0: a, 1: Q(2)}, {1: Q(1)}],
                               np.array([[1., -2.], [0., 1.]]))
        self.assertEqual(norm, 3)
        self.assertEqual(defect, Q(3, 2**80))

    def test_unresolved(self):
        for inverse, excess in ((0., 1), (1., 0)):
            result = _check([[(0, Q(1))]], [[(0, Q(1))]], [Q(1)], [Q(excess)],
                            [Q(0)], np.array([[inverse]]))
            self.assertFalse(result["strict_signs"])

    def test_coupled_two_spring(self):
        k = csr_matrix([[2., -1.], [-1., 2.]])
        data = refine(k, np.array([4., 0.]), csr_matrix(np.eye(2)),
                      np.array([3., 3.]), 1., 4, check=True)
        # 5x-y=7, 2y=x gives x=14/9 and y=7/9.
        self.assertTrue(data["check"]["strict_signs"])
        self.assertEqual(data["history"][-1]["active"], [0])
        self.assertAlmostEqual(data["history"][-1]["compression_N"], 5/3)
