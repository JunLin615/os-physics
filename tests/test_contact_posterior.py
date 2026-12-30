from fractions import Fraction as Q
from itertools import product
import unittest

from benchmarks.contact_posterior import case, study
from os_physics.contact_posterior import audit


class Posterior(unittest.TestCase):
    def test_single(self):
        r = audit([[2]], [5], [[1]], [1], [4], [2])
        self.assertEqual(r["solution_m"], (Q(3, 2),))
        self.assertEqual(r["cells"][0]["state"], "unresolved")
        self.assertEqual(r["dual_norm_squared_J"], Q(9, 2))

    def test_tiny_residual(self):
        r = audit([[1]], [1+Q(1, 2**90)], [[1]], [1], [1], [1])
        self.assertEqual(r["residual_N"], (Q(1, 2**90),))
        self.assertEqual(r["branch_changes"], [0])
        self.assertIsNone(r["solution_m"])
        self.assertEqual(r["cells"][0]["state"], "unresolved")
        r = audit([[1]], [1], [[1]], [1], [1], [1])
        self.assertEqual(r["cells"][0]["state"], "unloaded")

    def test_independent_enumeration(self):
        # Two degrees of freedom. Invert each branch by Cramer's rule.
        B = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1)]
        for f, g in product((-6, 0, 5), repeat=2):
            answers = []
            for mask in product((False, True), repeat=len(B)):
                a, b, c, d, e = 3, -1, 2, f, g
                for use, (u, v) in zip(mask, B):
                    if use:
                        a, b, c = a+2*u*u, b+2*u*v, c+2*v*v
                        d, e = d+2*u, e+2*v
                x, y = Q(d*c-e*b, a*c-b*b), Q(e*a-d*b, a*c-b*b)
                if tuple(u*x+v*y > 1 for u, v in B) == mask:
                    answers.append((x, y))
            (x, y), = answers
            for trial in ((0, 0), (3, -1), (x, y)):
                r = audit([[3, -1], [-1, 2]], [f, g], B, [1]*5, [2]*5, trial)
                if r["solution_m"] is not None:
                    self.assertEqual(r["solution_m"], (x, y))
                for cell, (u, v) in zip(r["cells"], B):
                    z = u*x+v*y-1
                    self.assertLessEqual((z-cell["center_m"])**2, cell["radius_m2"])
                    if cell["state"] != "unresolved":
                        self.assertEqual(cell["state"] == "loaded", z > 0)

    def test_opposed_stops(self):
        first, last = study(case([10, 3, -8, -6]))
        self.assertEqual(first["branch_changes"], [1])
        self.assertEqual([i for i, x in enumerate(last["solution_penetration_m"]) if x > 0],
                         [0, 4, 7, 8])

    def test_invalid(self):
        for matrix in ([[0]], [[-1]], [[1, 1]]):
            with self.assertRaises(ValueError):
                audit(matrix, [1], [[1]], [0], [1], [0])
