from fractions import Fraction as F
import unittest

from benchmarks.panel_common_calibration import feasible, interpolate


class CommonCalibration(unittest.TestCase):
    def test_disjoint_partitions(self):
        x = {"a": [0., 1., 0.]}
        y = {"a": [1., 0., 1.]}
        observed = {"a": .25}
        for t in (x, y):
            self.assertTrue(feasible([t], observed, .01))
        self.assertFalse(feasible([x, y], observed, .01))

    def test_reserve(self):
        t = {"a": [0., 0., 0.]}
        self.assertTrue(feasible([t], {"a": .001}, .001, reserve=.0004))
        self.assertFalse(feasible([t], {"a": .001}, .001, reserve=.0006))

    def test_recover_split_at_bias(self):
        vertices = feasible([{"a": [0., 1., 0.]}], {"a": .25}, 0.)
        for bias in (F(-1, 3000), F(0), F(1, 3000)):
            split = interpolate(vertices, bias)
            self.assertEqual(sum(split), 1)
            self.assertGreaterEqual(min(split), 0)
            self.assertEqual(split[1]+bias, F(1, 4))
        with self.assertRaises(ArithmeticError):
            interpolate(vertices, F(.01))
