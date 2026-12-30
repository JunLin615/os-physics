from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_gate_holdout import request
from benchmarks.base_probe_pencil import ideal
from os_physics.modal_pencil import certify, tail_error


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

    def test_high_leakage_and_readout(self):
        # Pythagorean rotation. A nominally low load drives the true high
        # mode. Compare constant-force response at half its period.
        s, c = Q(200, 10001), Q(9999, 10001)
        k = np.array([[1+3*s*s, 3*s*c], [3*s*c, 1+3*c*c]])
        args = (np.eye(2), k, [1, 4], np.eye(2), 1, [0, 2],
                [[1, 0], [1, 0]], [0, 1], [[0], [0]], [1], [0])
        report = tail_error(*args, mass_per_s=0, stiffness_s=0)
        self.assertGreater(report["readout_error_m"], s*c/2)
        self.assertLess(report["readout_error_m"], Q(1, 25))
        with self.assertRaises(ValueError):
            tail_error(*args, mass_per_s=-1, stiffness_s=0)

    def test_exact_and_perturbed_transfer(self):
        args = (np.eye(2), np.diag([1, 4]), [1, 4], np.eye(2), 1, [0, 2],
                [[0, 1], [0, 1]], [0, 1])
        options = dict(mass_per_s=0, stiffness_s=0)
        same = tail_error(*args, [[1], [1]], [1], [0], **options)
        self.assertEqual(same["readout_error_m"], 0)
        shifted = tail_error(*args, [[1], [1]], [Q(9, 10)], [0], **options)
        self.assertEqual(shifted["readout_error_m"], Q(1, 20))
        decay = tail_error(*args, [[1], [1]], [1], [1], **options)
        self.assertGreater(decay["readout_error_m"], 0)

    def test_panel_projection(self):
        from benchmarks.base_probe_panel import panel
        case = request(True)["structure"]
        xyz = np.rint(np.asarray(case["nodes_m"])*300).astype(int)
        for dy, dz, count in [(1, Q(1, 5), 4), (4, 2, 6)]:
            vertices, mean, pieces = panel(case, dy, dz)
            self.assertEqual(sum(w for w, _ in pieces), 1)
            self.assertEqual(len(vertices), count)
            self.assertEqual(sum(mean), 1)
            self.assertGreaterEqual(min(mean), 0)
            self.assertEqual(list(mean @ xyz), [60, Q(219, 10), Q(84, 5)])
        with self.assertRaises(ValueError):
            panel(case, 30, 5)

    def test_many_readouts(self):
        args = (np.eye(2), np.diag([1, 4]), [1, 4], np.eye(2), 1, [0, 2], [[0, 1], [0, 1]])
        options = dict(mass_per_s=0, stiffness_s=0)
        rows = tail_error(*args, [[0, 1], [0, 2]], [[1], [1]], [[1], [1]], [0], **options)
        self.assertEqual([r["readout_error_m"] for r in rows], [0, Q(1, 2)])

    def test_whole_degenerate_spectrum(self):
        report = tail_error(np.eye(2), np.eye(2), [1, 1], np.eye(2), 0, [0, 2],
                            [[0, 1], [0, 1]], [1, 1], [[0, 1], [0, 1]], [1, 1],
                            [1, 1], mass_per_s=1, stiffness_s=0)
        self.assertIsNone(report["cut_gap_lower_s2"])
        self.assertEqual(report["readout_error_m"], 0)

    def test_exact_motion_without_mass_normalization(self):
        # Physical equation is 1.01 times the candidate equation.
        m = Q(101, 100)
        report = tail_error([[m]], [[4*m]], [4], [[1]], 0, [0, 2],
                            [[m], [m]], [1], [[1], [1]], [1], [1],
                            mass_per_s=0, stiffness_s=Q(1, 4))
        self.assertGreater(report["normalized_error_m"], 0)
        self.assertEqual(report["direct_error_m"], 0)
        self.assertEqual(report["readout_error_m"], 0)

    def test_forced_scalar_direct_bound(self):
        # At t=pi/2, compare two undamped constant-load responses.
        report = tail_error([[1]], [[Q(401, 100)]], [4], [[1]], 0, [0, 2],
                            [[1], [1]], [1], [[1], [1]], [1], [0],
                            mass_per_s=0, stiffness_s=0)
        actual = (1-np.cos(np.sqrt(4.01)*np.pi/2))/4.01
        self.assertGreater(report["direct_error_m"], abs(actual-.5))
        self.assertLess(report["direct_error_m"], .006)
