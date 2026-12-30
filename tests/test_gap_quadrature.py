from fractions import Fraction as Q
import unittest

from benchmarks.replay_gap_switch import _box, study


class Quadrature(unittest.TestCase):
    def test_area_is_not_a_count(self):
        z = Q(0)
        data = ([Q(2), z], [z, z], [[z]*2]*2, [[z]*2]*2)
        row = _box(data, [Q(1), Q(3)], Q(1), [[1, 1]], Q(1, 4))
        for corner in row["corners"]:
            self.assertEqual(corner["at_least_active"], 1)
            self.assertEqual(corner["at_most_active"], 1)
            lo, hi = corner["weighted_active"]
            self.assertLessEqual(lo, .25)
            self.assertGreaterEqual(hi, .25)
            self.assertLess(hi-lo, 1.e-14)

    def test_depth_guard(self):
        for depth in (True, -1, 3):
            with self.assertRaisesRegex(ValueError, "depth"):
                study(2.3e-6, 1.e-8, depth)
