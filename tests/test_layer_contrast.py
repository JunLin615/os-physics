from fractions import Fraction as Q
import unittest
import numpy as np

from benchmarks.layer_contrast import combine
from benchmarks.layer_exact_work import scaled


class CommonWork(unittest.TestCase):
    def test_normalization(self):
        u = np.array([[Q(1), Q(7)]], object)
        v = np.array([[Q(1), Q(3)]], object)
        a, b = (1, 2), (2, 2)
        t, fields, coeff = combine({a: (4, u, v), b: (4, v, u)}, {a: 1, b: -1})
        self.assertEqual(t, 4)
        self.assertEqual(fields.tolist(), [[1, Q(11, 4)]])
        self.assertEqual(coeff.tolist(), [[1, Q(-1, 4)]])
        self.assertEqual(u[0, 1], 7)

    def test_reject_different_primal(self):
        a, b = (1, 2), (2, 2)
        u, v = np.array([[Q(1), Q()]]), np.array([[Q(2), Q()]])
        with self.assertRaises(ValueError):
            combine({a: (4, u, v), b: (4, v, u)}, {a: 1, b: -1})

    def test_signed_interval(self):
        row = dict(center_N="-3/2", radius_squared_N2="2")
        lo, hi = map(Q, scaled(row, 2))
        self.assertTrue(lo < -3 < hi < 0)
        self.assertGreaterEqual(min((lo+3)**2, (hi+3)**2), 8)
