from fractions import Fraction as Q
import unittest

from benchmarks.shoe_work_locations import locate, match


def path(y, z=(0, 0, 0), denominator=(1, 0, 0)):
    base = [d-i-j for d, i, j in zip(denominator, y, z)]
    return dict(piece=1, status="within", nodes=[0, 1, 2], bary=[base, y, z], fraction=[0, 1],
                shoe_J=1, platen_J=0, source_bin=0, shoe_yz_m=[0, 0],
                rate=[(Q(), Q(1), Q(1), Q(1))])


class Locations(unittest.TestCase):
    def test_same_chart(self):
        # y = t and (t+t²)/(1+t) in units of plate width.
        a = path([0, 1, 0])
        b = path([0, 1, 1], denominator=[1, 1, 0])
        self.assertEqual(match([a], [b], 0, 0)["common_J"], 1)

    def test_reordered_chart(self):
        a = path([0, 1, 0])
        b = dict(a, nodes=a["nodes"][::-1], bary=a["bary"][::-1])
        self.assertEqual(match([a], [b])["common_J"], 0)
        self.assertEqual(match([a], [b], 0)["common_J"], 1)

    def test_constant_separation(self):
        a = path([0, 1, 0])
        b = path([0, 1, 0], z=[.25, 0, 0])
        offset = Q(.01)/4
        self.assertEqual(match([a], [b], offset, 0)["common_J"], 1)
        self.assertEqual(match([a], [b], offset/2, 0)["common_J"], 0)

    def test_interior_crossing(self):
        a = path([0, 1, 0])
        b = path([.5, 0, 0])
        self.assertEqual(match([a], [b], 0, 0)["common_J"], 0)
        # The admissible interval is [3/8, 5/8].
        bound = Q(.01)/8
        first = match([a], [b], bound, 0)
        self.assertEqual(first["unresolved_edge_sum_J"], 1)
        exact = match([a], [b], bound, 3)
        self.assertEqual(exact["common_J"], .25)
        self.assertEqual(exact["unresolved_edge_sum_J"], 0)

    def test_irrational_crossing(self):
        a = path([0, 0, 1])
        b = path([0, 0, 0])
        # t² <= 1/2. Unresolved mass must cover the excess over sqrt(1/2).
        result = match([a], [b], Q(.01)/2, 6)
        upper = result["common_J"]
        self.assertGreater(upper**2, .5)
        self.assertLess((upper-result["unresolved_edge_sum_J"])**2, .5)

    def test_flagged_edges(self):
        good = path([0, 1, 0])
        bad = dict(good, piece=2, status="outside_initial_disk")
        result = match([good, bad], [bad, good], 0)
        self.assertEqual(result["common_J"], 2)
        self.assertEqual(result["within_upper_J"], 1)
        self.assertEqual(result["flagged_at_optimum_lower_J"], 1)
        # A non-unique optimum can avoid the flagged piece entirely.
        result = match([good], [bad, good], 0)
        self.assertEqual(result["flagged_at_optimum_lower_J"], 0)

    def test_invalid(self):
        a = path([0, 0, 1])
        b = path([0, 0, 1], denominator=[1, -2, 1])
        with self.assertRaises(ValueError):
            list(locate(a, b, 0, 2))
        with self.assertRaises(ValueError):
            list(locate(a, a, -1, 2))
