from fractions import Fraction as Q
import unittest

from os_physics.contact_range import contact_resultant


def patch(x, spring=1, error=0):
    return dict(vertices_m=[(x, 0, 0), (x+3, 0, 0), (x, 3, 0)], approach_m=[1]*6,
                gap_m=0, gap_error_m=error, spring_N_m=spring)


class Resultant(unittest.TestCase):
    def test_unequal_loads(self):
        row = contact_resultant([patch(-1), patch(3, 3)], depth=0)
        self.assertEqual(row["compression_N"], (4, 4))
        self.assertEqual(row["centroid_m"], [(3, 3), (1, 1), (0, 0)])

    def test_uncertain_remote_patch(self):
        row = contact_resultant([patch(-1), patch(3, 1, 1)], depth=1)
        self.assertEqual(row["compression_N"], (1, 3))
        self.assertEqual(row["centroid_m"][0], (0, 4))
        self.assertIsNone(contact_resultant([patch(1, 1, 1)], depth=1)["centroid_m"])

    def test_inactive_and_bad_stiffness(self):
        off = dict(patch(1), gap_m=2)
        self.assertIsNone(contact_resultant([off], depth=0)["centroid_m"])
        self.assertEqual(contact_resultant([off, patch(7)], depth=0)["centroid_m"][0], (8, 8))
        with self.assertRaises(ValueError):
            contact_resultant([patch(1, -1)], depth=1)

    def test_overlapping_intervals(self):
        row = contact_resultant([patch(-1, 1, Q(1, 2)), patch(9, 1, Q(1, 2))], depth=1)
        lo, hi = row["centroid_m"][0]
        self.assertLessEqual(lo, Q(5, 2))
        self.assertGreaterEqual(hi, Q(15, 2))
