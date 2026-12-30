from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.layer_shared_axial import conditional, compare


class CommonNormal(unittest.TestCase):
    def setUp(self):
        self.matrix = np.array([[Q(1)]*3])
        self.target = np.array([Q(1)])
        self.first = np.array([Q(10**6), Q(-10**6), Q()])

    def test_combination(self):
        second = np.array([Q(1), Q(1), Q(-1)])
        row = conditional(self.matrix, self.target, self.first, second)
        self.assertEqual(row["conditional_Pa"], [-1., 1.])
        self.assertEqual(row["coefficients"], ["1/4", "1/4", "1/2"])

    def test_separate(self):
        second = np.array([Q(3), Q(-1), Q(2)])
        row = conditional(self.matrix, self.target, self.first, second)
        self.assertEqual(row, {"conditional_Pa": [1., 2.]})

    def test_geometry(self):
        with self.assertRaises(ValueError):
            compare(([1], self.matrix, self.first), ([2], self.matrix, self.first))
        with self.assertRaises(ValueError):
            compare(([1], self.matrix, self.first), ([1], self.matrix*2, self.first))
