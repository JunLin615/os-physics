from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.guide_airy import contributions, strains, stress
from benchmarks.guide_panels import study
from benchmarks.guide_stripes import stripes


class DifferentStops(unittest.TestCase):
    def test_either_side(self):
        pair = (Q(1, 2), Q(3))
        for i, sign in enumerate((1, -1)):
            k = pair[i]
            trial = np.zeros((3, 3, 2))
            trial[1, 0, 0] = sign
            strain, end = strains(trial)
            dual = stress(2, [Q(2*sign), Q(), Q()], [[Q()]])
            bulk, spring, _, gap, total, sides = contributions(
                strain, end, dual, sign*(2+k), 0, 3, ratio=pair)
            self.assertEqual((bulk, spring, gap), (0, 0, 0))
            self.assertEqual(sides[i], (k, k))
            values = stripes([(Q(1), end, total, sides)], gap, [], [1], 2,
                             include_work=True, ratios=[pair])
            self.assertEqual(values[i]["work"]["joint_N"], [k/2]*2)
            self.assertEqual(values[1-i]["work"]["joint_N"], [0, 0])

    def test_equal_and_invalid(self):
        def run(k):
            strip = dict(cuts=[], weights=[1], depth=2, include_work=True)
            return study(3, 3, shared=True, strips=strip, ratios=[1, k])["cases"]
        self.assertEqual(run(2), run((2, 2)))
        for k in [(0, 1), (1, -1), [2], [1, 2, 3]]:
            with self.assertRaises(ValueError):
                run(k)

    def test_opposite_ramps(self):
        strip = dict(cuts=[], weights=[1], depth=2, include_work=True)
        def run(pair):
            return study(3, 3, shared=True, strips=strip, ratios=[pair, 1])["cases"]
        a, b = run((1, 3))[2], run((3, 1))[3]
        for x, y in zip(a["strips"], reversed(b["strips"])):
            self.assertAlmostEqual(float(x["work"]["radius_N"]), float(y["work"]["radius_N"]))
            for u, v in zip(x["work"]["joint_N"], y["work"]["joint_N"]):
                self.assertAlmostEqual(float(u), float(v))
