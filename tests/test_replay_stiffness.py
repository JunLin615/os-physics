from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.replay_stiffness import compare, exact


def tetrahedron(count):
    return dict(analysis="fixture", calls=1,
                nodes=[[0,0,0], [1,0,0], [0,1,0], [0,0,1]],
                cells=[[list(range(count)), np.eye(6).tolist()]], entries=[])


class Stiffness(unittest.TestCase):
    def test_linear_energy(self):
        result = exact(tetrahedron(12), [(0, 0), (0, 3), (3, 6), (4, 6)])
        self.assertEqual(result, {(0,0): Q(1,2), (0,3): Q(-1,6),
                                  (3,6): 0, (4,6): Q(1,6)})

    def test_quadratic_moments(self):
        result = exact(tetrahedron(30), [(0, 0), (12, 12)])
        self.assertEqual(result, {(0,0): Q(3,10), (12,12): Q(4,5)})

    def test_exchange(self):
        a = tetrahedron(12)
        b = dict(a, entries=[[3,6,1e-20], [0,3,-.166]])
        result = compare(a, b)
        self.assertEqual(result["exact_zeros"], 1)
        self.assertEqual(result["support_changes"][0]["exact_N_m"], "-1/6")
        self.assertIn("unresolved", compare(a, dict(b, calls=2)))
