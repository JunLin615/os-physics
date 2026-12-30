from fractions import Fraction as Q
import unittest

from benchmarks.layer_leakage import minimum, study


class BestSupport(unittest.TestCase):
    def test_fractional_fill(self):
        full = dict(a=Q(2), b=Q(1), c=Q(2))
        local = dict(a=Q(1), b=Q(1))
        self.assertEqual(minimum(full, local, Q(2)), Q(1, 4))
        self.assertEqual(minimum(full, local, Q(5)), Q(3, 5))
        with self.assertRaises(ValueError):
            minimum(full, local, Q(6))

    def test_two_triangles(self):
        # Corner away from the diagonal: the optimal function is
        # (1-y-z)^2 on y+z <= 1. Outside the half-width square
        # two half-scale triangles each retain (1/2)^4 of its mass.
        row = list(study(2, (1, 1)))
        self.assertEqual(row[1], 2*Q(1, 2)**4)
        self.assertEqual(row, row[::-1])
        self.assertEqual(row[0], Q(5, 16))
        self.assertEqual(row, list(study(1, (2, 2))))

    def test_aligned(self):
        for sizes in ((1, 1), (1, 2), (2, 2)):
            self.assertEqual(list(study(4, sizes)), [0]*4)
