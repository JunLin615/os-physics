from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.guide_area import contact_area
from benchmarks.guide_stripes import split, stripes


def panel(value, slope=0, width=1):
    return Q(width), np.array([Q(value), Q(slope)]), np.array([Q(), Q()]), None


class Strips(unittest.TestCase):
    def test_nonmidpoint(self):
        # Bernstein coefficients of x² on [0,1].
        a, b = split([Q(), Q(), Q(1)], Q(1, 3))
        self.assertEqual(a, [0, 0, Q(1, 9)])
        self.assertEqual(b, [Q(1, 9), Q(1, 3), 1])

    def test_budget_spent_once(self):
        # First strip active, second open. Equal unit prices after scaling.
        rows = [panel(2, width="1/2"), panel(0, width="1/2")]
        result = stripes(rows, Q(1, 8), ["1/2"], [-2, 1], 0)[0]
        self.assertEqual(result["independent"], [-2, Q(-3, 2)])
        self.assertEqual(result["joint"], [-2, Q(-7, 4)])

    def test_whole_face(self):
        for gap in (Q(), Q(1, 1000)):
            for value in (-2, 0, 1, 2):
                rows = [panel(value)]
                a = stripes(rows, gap, [], [1], 3)
                b = contact_area(rows, gap, 3)
                self.assertEqual([row["joint"] for row in a],
                                 [row["active_fraction"] for row in b])

    def test_cut_not_at_seam(self):
        # 2(2x−1) crosses +1 at 3/4 and −1 at 1/4.
        rows = [panel(-1, 1, "1/2"), panel(1, 1, "1/2")]
        a, b = stripes(rows, Q(), ["1/3", "2/3"], [-1, 0, 1], 6)
        for result, answer in ((a, Q(3, 4)), (b, Q(-3, 4))):
            lo, hi = result["joint"]
            self.assertTrue(lo <= answer <= hi)
            self.assertLessEqual(hi-lo, Q(1, 64))

    def test_invalid(self):
        for cuts in ([0], [1], ["1/2", "1/2"], []):
            with self.assertRaises(ValueError):
                stripes([panel(2)], Q(), cuts, [1, -1], 1)

    def test_work_with_uniform_pressure(self):
        row = (Q(1), np.array([Q(2)]), np.array([Q(3)]), None)
        plus, minus = stripes([row], Q(), ["1/3"], [-1, 1], 2, include_work=True)
        self.assertEqual(plus["work"]["forces_N"], [[Q(1, 6)]*2, [Q(1, 3)]*2])
        self.assertEqual(plus["work"]["joint_N"], [Q(1, 6)]*2)
        self.assertEqual(minus["work"]["joint_N"], [0, 0])

    def test_dual_ramp(self):
        row = (Q(1), np.array([Q(1), Q(1)]), np.array([Q(1), Q(2)]), None)
        result = stripes([row], Q(1, 100), ["1/2"], [-1, 1], 2, include_work=True)[0]
        work = result["work"]
        self.assertLess(work["radius_N"], work["separate_radius_N"])
        self.assertTrue(work["joint_N"][0] <= Q(1, 8) <= work["joint_N"][1])
        self.assertGreaterEqual(work["radius_N"]**2, Q(1, 400))
