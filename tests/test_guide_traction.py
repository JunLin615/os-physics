from fractions import Fraction as Q
from itertools import product
import unittest

from os_physics.guide_front import generalized, pressure_budget
from benchmarks.guide_traction import check
from benchmarks.guide_relaxation import study


class Traction(unittest.TestCase):
    def test_single_saturated(self):
        # A=k=1, uniform trial 1, load 4. Equilibrium 2 attains
        # the half-residual force radius exactly.
        budget = pressure_budget([[1]], [[2, 2]], 1, 1)
        self.assertEqual(budget["radius_N"], 1)
        for invalid in ([[0]], [[-1]]):
            with self.assertRaises(ValueError):
                pressure_budget(invalid, [[1, 2]], 1, 1)

    def test_correlated_metric(self):
        matrix = [[3, 1], [1, 2]]
        box = [[-1, 2], [-3, -1]]
        upper = pressure_budget(matrix, box, 1, 1)["dual_norm_squared_upper_J"]
        for a, b in product(*box):
            self.assertLessEqual(Q(2*a*a-2*a*b+3*b*b, 5), upper)

    def test_affine(self):
        # Integral from 1/2 to 1 of (x-1/2)*x is 5/48.
        a = generalized(1, 1, 1, [[0, 0], [1, 1]], .5, depth=1)
        self.assertEqual(a, ((Q(1, 96),)*2,)*2+((Q(5, 96),)*2,)*2)
        b = generalized(1, 1, 1, [[0, 0], [-1, -1]], .5, direction=-1, depth=1)
        self.assertEqual(b, tuple((-x, -x) for x, _ in a))

    def test_two_sides(self):
        a, b = (check(study(4, 0, s, 2, 2), 1) for s in (16, -16))
        self.assertEqual(a["faces"], b["faces"][::-1])
        self.assertEqual(a["residual_N"], [[-y, -x] for x, y in b["residual_N"]])
        self.assertEqual(check(study(4, 1, 0, 2, 2), 1)["bound"]["radius_N"], 0)
