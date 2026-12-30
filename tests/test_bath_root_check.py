from fractions import Fraction as Q
import unittest

from benchmarks.bath_root_check import roots, outward, study


class RootCheck(unittest.TestCase):
    def test_tangent_and_endpoint(self):
        self.assertEqual(roots(Q(4), Q(-4), Q(1), Q(1), Q(1, 100)), [(Q(1, 2), Q(1, 2))])
        self.assertEqual(roots(Q(1), Q(-1), Q(0), Q(1), Q(1, 100)), [(0, 0), (1, 1)])
        lo, hi = roots(Q(0), Q(3), Q(-1), Q(1), Q(1, 10**20))[0]
        self.assertLessEqual(Q(outward(lo, -1)), Q(1, 3))
        self.assertGreaterEqual(Q(outward(hi, 1)), Q(1, 3))

    def test_hot(self):
        row = study(True)
        self.assertFalse(row["partial_masks_checked"])
        self.assertEqual([v["active"] for v in row["candidates"] if v["status"] == "consistent"],
                         [0, 12, 12])
