from fractions import Fraction as Q
import unittest

import numpy as np

from os_physics.guide_regions import classify, controls


class Regions(unittest.TestCase):
    def test_tangent(self):
        a = classify([(1, 1)]*16, 1, 16)
        self.assertEqual(a["counts"]["unloaded_boundary"], 256)
        self.assertEqual(a["fraction"], [0, 0])
        b = classify([(1, 1+Q(1, 2**200))]*16, 1, 8)
        self.assertEqual(b["counts"]["unresolved"], 64)

    def test_half(self):
        box = [(Q(i, 3),)*2 for i in range(4) for j in range(4)]
        result = classify(box, .5, 8)
        self.assertEqual(result["fraction"], [Q(3, 8), Q(1, 2)])
        self.assertEqual(result["unresolved_yz"], [[4, j] for j in range(8)])
        self.assertEqual(classify(box, .5, 8, -1)["counts"]["open"], 64)

    def test_project(self):
        residual = [(1, 1)]+[(0, 0)]*15
        box = controls(np.eye(16).tolist(), residual, [0]*16)
        self.assertEqual(box[0], (0, 1))
        # Both the zero correction and the free correction belong.
        from os_physics.guide_front import _basis
        p = _basis(1)[0][:, 0]
        for (a, b), value in zip(box, np.outer(p, p).flat):
            self.assertLessEqual(a, min(0, value))
            self.assertGreaterEqual(b, max(0, value))

    def test_inputs(self):
        with self.assertRaises(ValueError):
            classify([(0, 1)]*16, 1, 3)
        with self.assertRaises(ValueError):
            classify([(1, 0)]*16, 1, 2)

    def test_quartic_split(self):
        u = [0]*25
        u[5:7] = [1, 1]
        box = controls(np.eye(25).tolist(), [(0, 0)]*25, u)
        self.assertEqual(box, [(Q(i, 4),)*2 for i in range(5) for _ in range(5)])
        self.assertEqual(classify(box, .5, 8)["unresolved_yz"], [[4, j] for j in range(8)])
