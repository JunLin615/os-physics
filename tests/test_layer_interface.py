from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.layer_exact_work import SHAPE, integrated
from benchmarks.layer_interface import controls, envelope, profiles


class MovingJoint(unittest.TestCase):
    def test_primitive(self):
        data = np.zeros((6, 2, *SHAPE), object)
        data[3, 0, 2, 2, 1] = Q(3)
        data[3, 1, 3, 1, 4] = Q(5)
        data[0, 1, 0, 2, 0] = Q(7)
        data[2, 0, 2, 2, 1] = Q(-2)
        p = integrated(data, 20, Q(1, 4), primitive=True)
        np.testing.assert_array_equal(p.sum(axis=0), integrated(data, 20, Q(1, 4)))
        volume = Q(1, 300*200**2)
        self.assertEqual(p[6, 0, 1], volume*Q(5, 2)*15/(20*6*4*6))
        self.assertEqual(p[3, 0, 1], volume*Q(14, 4)/(20*3*5*2))

    def test_interior_extremum(self):
        p = np.array([Q(), Q(1), Q(-1)])
        self.assertEqual(list(controls(p, Q(1, 4), Q(3, 4))), [Q(3, 16), Q(5, 16), Q(3, 16)])

    def test_nominal_and_range(self):
        data = profiles(False)
        np.testing.assert_array_equal(data[0].sum(axis=0), data[1, 0])
        low, high = envelope(data, 0, False)["limits_N"]
        self.assertAlmostEqual(low, -114.75550429, places=5)
        self.assertAlmostEqual(high, -86.16125632, places=5)
        a, b = envelope(data, 1000, False)["limits_N"]
        self.assertTrue(a < low < high < b < 0)
        with self.assertRaises(ValueError):
            envelope(data, 3334, False)
