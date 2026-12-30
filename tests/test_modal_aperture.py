from fractions import Fraction as Q
import unittest

from os_physics.modal_aperture import capped_minimum


class Aperture(unittest.TestCase):
    def test_linear_ramp(self):
        # Field x on the unit square. Fill 0 <= x <= 1/cap.
        for cap in (1, Q(9, 8), 3, 13):
            for steps in (0, 8, 60):
                result = capped_minimum([.5, .5], [[0, 1, 0], [1, 0, 1]], cap, steps=steps)
                lo, hi = result["minimum"]
                self.assertLessEqual(lo, Q(1, 2*cap))
                self.assertGreaterEqual(hi, Q(1, 2*cap))
                a, b = result["sublevel_areas"]
                t = result["upper_weight"]
                self.assertEqual(cap*((1-t)*a+t*b), 1)
                self.assertTrue(0 <= t <= 1)
                if steps == 60:
                    self.assertLess(hi-lo, Q(1, 10**30))

    def test_flat_ties(self):
        low, high = capped_minimum([1], [[-2]*3], 4)["minimum"]
        self.assertEqual((low, high), (-2, -2))
        report = capped_minimum([Q(1, 4), Q(3, 4)], [[1]*3, [-1]*3], Q(6, 5))
        # 90% on the negative triangle, 10% on the positive one.
        self.assertEqual(report["minimum"], (Q(-4, 5), Q(-4, 5)))

    def test_invalid_inputs(self):
        for args in (([1], [[1, 2]], 1), ([.5], [[1, 2, 3]], 2), ([1], [[0]*3], .9)):
            with self.assertRaises(ValueError):
                capped_minimum(*args)
