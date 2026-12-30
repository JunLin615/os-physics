from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_basis_replay import compare
from benchmarks.base_probe_rayleigh import quadratic, study


class BinaryQuotient(unittest.TestCase):
    def test_large_exponent_gap_and_cancellation(self):
        tiny = np.ldexp(1., -500)
        matrix = np.array([[1., -1., tiny], [-1., 1., 0.], [tiny, 0., tiny]])
        x = np.array([1., 1., .25])
        expected = sum(Q(float(a))*Q(float(b))*Q(float(c)) for row, a in zip(matrix, x)
                       for b, c in zip(row, x))
        self.assertEqual(expected, Q(9, 16*2**500))
        self.assertEqual(quadratic(matrix)(x), expected)
        matrix[0, 1] = 2.
        with self.assertRaises(ValueError):
            quadratic(matrix)

    def test_only_first_pair_modified(self):
        _, a = compare(low=2, high=3, count=9)
        b = {k: v.copy(order="K") for k, v in a.items()}
        b["square_3"][0] *= .999
        result = study(a, b, low=2, high=3, count=9)
        trials = {(r["archive"], r["change"]): r["report"] for r in result["trials"]}
        self.assertNotEqual(trials["first", "original"], trials["first", "swap_first"])
        self.assertEqual(trials["first", "original"], trials["first", "swap_second"])
        self.assertEqual(trials["first", "swap_pair"], trials["second", "original"])
        self.assertEqual(trials["first", "quotients"], trials["second", "quotients"])
