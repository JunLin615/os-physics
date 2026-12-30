from fractions import Fraction as Q
import unittest

from os_physics.contact_range import contact_centroid


class Centroid(unittest.TestCase):
    face = [(-1, 0, 2), (1, 0, 2), (-1, 2, 2)]

    def test_linear_pressure(self):
        # Pressure proportional to barycentric B moves centroid to
        # (1/4, 1/2, 1/4) in barycentric coordinates.
        row = contact_centroid(self.face, [0, 2, 0, 1, 0, 1], 0, depth=0)
        self.assertEqual(row["centroid_m"], [(0, 0), (Q(1, 2),)*2, (2, 2)])

    def test_clipped_pressure(self):
        row = contact_centroid(self.face, [0, 2, 0, 1, 0, 1], 1, depth=1)
        self.assertEqual(row["centroid_m"], [(Q(1, 2),)*2, (Q(1, 4),)*2, (2, 2)])

    def test_zero_force_or_degenerate(self):
        row = contact_centroid(self.face, [1]*6, 0, gap_error_m=1, depth=2)
        self.assertIsNone(row["centroid_m"])
        with self.assertRaises(ValueError):
            contact_centroid([(0, 0, 1)]*3, [1]*6, 0, depth=0)

    def test_shift_and_error(self):
        e = Q(1, 100)
        shift = 10**15
        shifted = [(x+shift, y, z) for x, y, z in self.face]
        row = contact_centroid(shifted, [1]*6, 0, node_error_m=e, depth=2)
        lo, hi = row["centroid_m"][0]
        self.assertLess(hi-lo, Q(1, 10))
        for sign in [-1, 1]:
            pressure = [1+sign*e]+[1]*5
            actual = contact_centroid(self.face, pressure, 0, depth=2)["centroid_m"][0][0]
            self.assertLessEqual(lo, shift+actual)
            self.assertGreaterEqual(hi, shift+actual)
