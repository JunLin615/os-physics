from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.guide_area import affordable, contact_area
from benchmarks.guide_panels import study


def panel(mean, slope=0, total=0):
    return (Q(1), np.array([Q(mean), Q(slope)]), np.array([Q(total), Q()]), None)


class Area(unittest.TestCase):
    def test_cheapest_first(self):
        self.assertEqual(affordable([(Q(2), Q(3, 4)), (Q(1), Q(1, 4))], Q(1)), Q(5, 8))

    def test_uniform_and_grazing(self):
        for value in (0, 1, 2, -2):
            for row, sign in zip(contact_area([panel(value)], Q(), 2), (1, -1)):
                self.assertEqual(row["active_fraction"], [float(sign*value > 1)]*2)
                self.assertEqual(row["disagreement_upper"], 0)
        row = contact_area([panel(1)], Q(1, 10**30), 2)[0]
        self.assertEqual(row["active_fraction"], [0, 1])

    def test_costs(self):
        # z=1 and b=1 cost at least 3 per missed unit.
        hot = contact_area([panel(2, total=3)], Q(1, 4), 2)[0]
        self.assertEqual(hot["active_fraction"], [Q(11, 12), 1])
        cold = contact_area([panel(0)], Q(1, 4), 2)[0]
        self.assertEqual(cold["active_fraction"], [0, Q(1, 4)])

    def test_sharpen_linear_front(self):
        # Exact manufactured trace 2P1, active measure 1/4 per side.
        last = Q(1)
        for depth in (2, 4, 6):
            a, b = contact_area([panel(0, 2)], Q(1, 10000), depth)
            self.assertEqual(a, b)
            lo, hi = a["active_fraction"]
            self.assertTrue(lo <= Q(1, 4) <= hi)
            self.assertLess(a["disagreement_upper"], last)
            last = a["disagreement_upper"]

    def test_shared(self):
        tangent, ramp, a, b = study(3, 4, shared=True, area_depth=3)["cases"]
        self.assertEqual(tangent["area"][0]["active_fraction"][0], 0)
        for row in (a, b, ramp):
            for side in row["area"]:
                lo, hi = side["active_fraction"]
                self.assertTrue(0 <= lo <= hi <= 1)
