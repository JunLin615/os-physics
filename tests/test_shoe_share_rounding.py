from fractions import Fraction as Q
import math
import unittest

from benchmarks.shoe_share_rounding import _common, interval, summarize, SHOE_SHARE


class ShareRounding(unittest.TestCase):
    def test_corner_and_clipped(self):
        self.assertEqual(interval((1, 9), (1, 2), (2, 5)), (Q(1, 6), Q(1, 2)))
        self.assertEqual(interval((4, 5), (1, 2), (2, 5)), (Q(1, 5), Q(1, 2)))
        self.assertEqual(interval((6, 7), (1, 2), (2, 5)), (Q(1, 6), Q(1, 3)))
        self.assertIsNone(interval((1, 2), (1, 2), (2, 5)))
        self.assertEqual(interval((7, 7), (1, 2), (2, 5)), (Q(2, 7),)*2)

    def test_gap_hidden_by_display(self):
        f = Q(SHOE_SHARE)
        self.assertEqual(float(f+Q(1, 2**70)), float(f))
        result = _common([(7, (f, f)), (8, (f+Q(1, 2**70), 1))])
        self.assertEqual(result["conflict"], [8, 7])
        self.assertEqual(result["gap"], [2.**-70]*2)
        self.assertTrue(_common([(0, (0, f)), (1, (f, 1))])["nominal"])

    def test_staged_heat(self):
        chord = dict(initial_Pa=[1., 0.], change_Pa=[1., 0.], cap_Pa=[1., 1.],
                     interval=[0., 1.], stiffness_Pa_m=1.)
        area = .1
        row = dict(piece=3, chord=chord, fraction=[0., 1.], work_J_m2=1.,
                   shoe_yz_m=[0., 0.], shoe_J=area*SHOE_SHARE, platen_J=area*(1-SHOE_SHARE))
        self.assertEqual(summarize([row], {(0, 0): area})["above_rate"], 0)
        w = math.nextafter(1., 2.)
        over = dict(row, work_J_m2=w, shoe_J=row["shoe_J"]*w, platen_J=row["platen_J"]*w)
        result = summarize([over], {(0, 0): area})
        self.assertEqual(result["staged_excluded"], 1)
        self.assertEqual(result["work_only_excluded"], 1)
        with self.assertRaises(ValueError):
            summarize([dict(row, shoe_J=.01)], {(0, 0): area})
