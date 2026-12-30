from fractions import Fraction as Q
import unittest

from benchmarks.shoe_disjoint_flow import bounds
from benchmarks.shoe_transport import transport


def piece(i, a=0, b=1, u=1, v=1, work=1):
    return dict(piece=i, fraction=[a, b], nodes=[0, 1],
                bary=[[1, 0, 0], [0, 0, 0]], source_bin=0, shoe_yz_m=[0, 0],
                shoe_J=work, platen_J=0, rate=[(a, b, u, v)])


class Disjoint(unittest.TestCase):
    def test_crossing(self):
        # min(3t,1) integrated over a full leg
        left, right = [piece(0)], [piece(0, u=0, v=3)]
        out = bounds(left, right, 0, 0)
        self.assertEqual(out["gap_J"], 0)
        self.assertLessEqual(out["matched_J"][0], Q(5, 6))
        self.assertGreaterEqual(out["matched_J"][1], Q(5, 6))
        self.assertEqual(out["matched_J"], transport(left, right, 0, 0, rate_cuts=True)["matched_J"])

    def test_touch_is_allowed(self):
        left = [piece(0, work=.75)]
        right = [piece(0, b=.5), piece(1, a=.5)]
        self.assertEqual(bounds(left, right, 0, 0)["matched_J"], [.75, .75])
        right[1] = piece(1, a=Q(1, 2)-Q(1, 2**65))
        with self.assertRaises(ValueError):
            bounds(left, right, 0, 0)

    def test_chart_depth(self):
        right = [dict(piece(0), bary=[[1, -1, 0], [0, 1, 0]])]
        self.assertEqual(bounds([piece(0)], right, .005, 0)["matched_J"], [0., 1.])
        self.assertEqual(bounds([piece(0)], right, .005, 1)["matched_J"], [.5, .5])

    def test_marked_options(self):
        marked = {"early": {(1, 0)}, "both": {(0, 0)}, "none": set()}
        left = [piece(0, work=.75)]
        right = [piece(0, b=.5), piece(1, a=.5)]
        out = bounds(left, right, 0, 0, markings=marked)
        self.assertEqual(out["involved_J"], dict(early=[.25, .5], both=[.75, .75], none=[0., 0.]))
        with self.assertRaises(ValueError):
            bounds(left, right, 0, 0, markings=dict(wrong={(0, 1)}))

    def test_marked_uncertainty(self):
        right = [dict(piece(0), bary=[[1, -1, 0], [0, 1, 0]])]
        for depth, expected in enumerate(([0., 1.], [.5, .5])):
            out = bounds([piece(0)], right, .005, depth, markings=dict(flagged={(1, 0)}))
            self.assertEqual(out["involved_J"]["flagged"], expected)
