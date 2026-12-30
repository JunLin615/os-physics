"""Exact tensor row checks without an eigensolve."""
from fractions import Fraction as Q
from math import comb
import unittest

import numpy as np

from benchmarks.base_probe_aperture_rational import cubic, exact, horizontal, inverse, mean, paths


class Rational(unittest.TestCase):
    def test_primitives(self):
        for knots in ((50, 50, 50), (25, 50, 50), (42, 50, 58)):
            t = [0]*4+list(knots)+[100]*4
            # Cubic B-spline coefficients for z³ are products of adjacent knots.
            coeff = np.array([Q(t[i+1]*t[i+2]*t[i+3]) for i in range(7)], object)
            for z in (2, 41, 50, 51, 58, 98):
                self.assertEqual(cubic(knots, z) @ coeff, z**3)
                self.assertEqual(mean(knots, z) @ coeff, z**3+4*z)
            self.assertEqual(cubic(knots, 100) @ coeff, 100**3)
        self.assertEqual(horizontal(89) @ [Q(50*i, 3)**3 for i in range(7)], 89**3)

    def test_conversion(self):
        evaluation = np.array([[comb(4, j)*Q(i, 4)**j*Q(4-i, 4)**(4-j)
                                for j in range(5)] for i in range(5)], object)
        np.testing.assert_array_equal(inverse() @ evaluation, np.eye(5, dtype=int))

    def test_reflection(self):
        segments = paths((25, 50, 75))
        a = exact((25, 50, 50), segments)
        b = exact((50, 50, 75), segments, True)
        self.assertTrue(all(isinstance(v, Q) for v in a.flat))
        np.testing.assert_array_equal(a.reshape(-1, 7), b.reshape(-1, 7)[:, ::-1])
        np.testing.assert_array_equal(a.sum(axis=1), np.zeros(len(a), int))
