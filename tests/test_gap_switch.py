from fractions import Fraction as Q
import unittest

from benchmarks.replay_gap_switch import _box, study


class Switch(unittest.TestCase):
    def test_interior_minimum(self):
        # p_i = max(0, h_i)/1.5, h = (1+a+b, 1+a-b) with |a|,|b| <= 3/4.
        # Minimum 1/3 at a=-3/4,b=0 is below every corner.
        z = Q(0)
        data = ([Q(1), Q(1)], [z, z], [[Q(1, 2), z], [z, Q(1, 2)]], [[z, z], [z, z]])
        row = _box(data, [Q(1)]*2, z, [[1, 1], [1, -1]], Q(3, 4))
        lo, hi = row["compression_N"]
        self.assertLessEqual(lo, Q(1, 3))
        self.assertGreaterEqual(hi, Q(7, 3))
        self.assertAlmostEqual(lo, 1/3)
        self.assertAlmostEqual(hi, 7/3)
        self.assertTrue(all(c["compression_N"][0] > .6 for c in row["corners"]))
        self.assertEqual(row["corners"][-1]["at_most_active"], 1)
        self.assertEqual(row["flat_increase"]["at_least_active"], 2)

    def test_transpose_screen(self):
        # Row sums below one do not suffice for the weighted transpose.
        z = Q(0)
        data = ([Q(1)]*2, [z]*2, [[Q(3, 5), z]]*2, [[z]*2]*2)
        self.assertIn("unresolved", _box(data, [Q(1)]*2, z, [[1, 1]], Q(1)))

    def test_coupon(self):
        row = study(2.3e-6, 5.e-8)
        self.assertLess(row["dual_inf"], 1)
        self.assertTrue(any(c["at_most_active"] < 24 for c in row["corners"]))
        self.assertAlmostEqual(row["compression_N"][0], 17.5/1.06, places=8)
        self.assertAlmostEqual(row["compression_N"][1], 52.5/1.06, places=8)
