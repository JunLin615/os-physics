from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_gate_holdout import request
from benchmarks.base_probe_pencil import ideal
from os_physics.modal_pencil import certify


class Pencil(unittest.TestCase):
    def test_repeated_cluster_and_cut(self):
        # Rational rotation within an exactly repeated pair.
        v = [[Q(3, 5), Q(-4, 5), 0], [Q(4, 5), Q(3, 5), 0], [0, 0, Q(-1, 2)]]
        args = (np.diag([1, 1, 4]), np.diag([2, 2, 20]), [2, 2, 5], v)
        box = certify(*args, 2)
        self.assertEqual(box["cut_gap_lower_s2"], 3)
        self.assertEqual(box["projector_error"], 0)
        with self.assertRaises(ArithmeticError):
            certify(*args, 1)

    def test_rotation_and_rescaling(self):
        # Exact high mode rotates from e2 by angle arcsin(20/101).
        s, c = Q(20, 101), Q(99, 101)
        m = np.diag([Q(999, 1000), Q(999, 1000)])
        k = np.array([[1+2*s*s, 2*s*c], [2*s*c, 1+2*c*c]])
        box = certify(m, k, [1, 3], np.eye(2), 1)
        self.assertGreater(box["projector_error"], s)
        self.assertLess(box["projector_error"], Q(1, 3))
        self.assertGreater(box["square_error_s2"], Q(3, 999))
        with self.assertRaises(ValueError):
            certify(m, np.tril(k), [1, 3], np.eye(2), 1)
        with self.assertRaises(ArithmeticError):
            certify(m, k, [1, 3], np.zeros((2, 2)), 1)

    def test_ideal_affine_energy(self):
        case = request(True)["structure"]
        k, m = ideal(case)
        x = np.rint(np.array(case["nodes_m"])*300).astype(object)
        u = np.zeros(x.shape, dtype=object)
        u[:, 0] = [Q(int(v), 300) for v in x[:, 0]]
        # Unit x extension on 0.002 m³ with lambda=mu=480000 Pa.
        self.assertEqual(u.ravel() @ k @ u.ravel(), 2880)
        u[:, 0] = 1
        self.assertTrue(np.all(k @ u.ravel() == 0))
        self.assertEqual(u.ravel() @ m @ u.ravel(), Q(12, 5))
