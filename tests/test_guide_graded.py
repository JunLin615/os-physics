from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.guide_airy import contributions, strains, stress
from benchmarks.guide_panels import study
from benchmarks.guide_stripes import stripes


class Graded(unittest.TestCase):
    def test_constant_solution(self):
        trial = np.zeros((3, 3, 2))
        trial[1, 0, 0] = 1
        strain, end = strains(trial)
        dual = stress(2, [Q(7), Q(), Q()], [[Q()]])
        for k in [Q(1, 2), Q(3)]:
            _, _, _, gap, total, sides = contributions(strain, end, dual, 2+k, 0, 3, ratio=k)
            self.assertEqual(gap, 0)
            self.assertEqual(sides, [(k, k), (0, 0)])
            panel = (Q(1), end, total, sides)
            plus = stripes([panel], gap, [], [1], 2, include_work=True, ratios=[k])[0]
            self.assertEqual(plus["work"]["joint_N"], [k/2]*2)
            self.assertEqual(plus["joint"], [1, 1])

    def test_seam_inside_strip(self):
        panels = [(w, np.array([Q(2)]), np.array([Q(3)]), None)
                  for w in (Q(1, 4), Q(3, 4))]
        def measure(gap):
            return stripes(panels, gap, ["1/2"], [1, 0], 1,
                           include_work=True, ratios=[1, 3])[0]["work"]
        self.assertEqual(measure(Q())["forces_N"], [[Q(5, 16)]*2, [Q(3, 8)]*2])
        self.assertEqual(measure(Q(1, 4))["radius_N"], Q(1, 4))

    def test_unit_equivalence(self):
        config = dict(cuts=["1/3"], weights=[1, -1], depth=1, include_work=True)
        rows = [study(3, 3, shared=True, strips=config, ratios=k)["cases"]
                for k in (None, [1, 1])]
        for a, b in zip(*rows):
            self.assertEqual(a["twice_gap"], b["twice_gap"])
            self.assertEqual(a["strips"], b["strips"])

    def test_invalid(self):
        for ratios in ([1, 0], [1], [], [1, -2]):
            with self.assertRaises(ValueError):
                study(3, shared=True, strips={}, ratios=ratios)
