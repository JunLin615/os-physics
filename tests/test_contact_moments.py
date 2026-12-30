from fractions import Fraction as Q
from math import pi
import unittest

from os_physics.contact_range import contact_moments


class Moments(unittest.TestCase):
    def test_affine_half(self):
        data = contact_moments([0, 1, 0, .5, 0, .5], .5, depth=1)
        self.assertEqual(data["fraction"], (Q(1, 4),)*2)
        self.assertEqual(data["mean_m"], (Q(1, 24),)*2)

    def test_hidden_disk(self):
        # 1 - (8x-2)^2 - (8y-2)^2, all six input samples negative.
        old = contact_moments([-7, -39, -39, -7, -7, -7], 0, depth=0)
        for depth in (2, 4, 6, 8):
            data = contact_moments([-7, -39, -39, -7, -7, -7], 0, depth=depth)
            for key, target in (("fraction", pi/32), ("mean_m", pi/64)):
                a, b = data[key]
                self.assertTrue(old[key][0] <= a < target < b <= old[key][1])
            old = data
        self.assertLess(b-a, 1.e-4)

    def test_tangent_and_zero(self):
        for values, area, mean in (([0]*6, 0, 0), ([1, 1, 1, 0, 1, 0], 1, Q(1, 3))):
            result = contact_moments(values, 0, depth=3)
            self.assertEqual(result["fraction"], (area, area))
            self.assertEqual(result["mean_m"], (mean, mean))

    def test_depth(self):
        with self.assertRaises(ValueError):
            contact_moments([0]*6, 0, depth=-1)

    def test_coupon(self):
        from benchmarks.replay_gap_patch import audit
        row = audit(0)
        self.assertLess(row["free_residual_N"], 1.e-8)
        self.assertLess(row["fixed_N"][1], row["sampled_N"]-.02)
        self.assertGreater(row["fixed_N"][0], 17.4275)
        self.assertLess(row["fixed_share"][1], .823)
