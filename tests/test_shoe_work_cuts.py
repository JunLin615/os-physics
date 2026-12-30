from fractions import Fraction as Q
import unittest

from benchmarks.shoe_work_cuts import group, tail


def piece(i, lo, hi):
    row = dict(piece=i, source_bin=0, shoe_yz_m=[0, 0], fraction=[0, 1],
               shoe_J=1, platen_J=0, nodes=[0, 1, 3])
    return row, (lo, hi)


class WorkCuts(unittest.TestCase):
    def test_point(self):
        for interval in [(0, 0, 0, 0), (0, 0, 0, 1), (-1, 0, 0, 0)]:
            self.assertEqual(tail(interval, 0, False), (0, 0))
            self.assertEqual(tail(interval, 0, True), (1, 1))

    def test_bounds(self):
        self.assertEqual(tail((0, Q(2, 3), 1, 1), Q(1, 2), False), (Q(1, 3), 1))
        self.assertEqual(tail((0, 0, Q(1, 3), 1), Q(1, 2), True), (0, Q(2, 3)))
        with self.assertRaises(ValueError):
            tail((0, 0, 2, 1), 1, True)

    def test_time_separation(self):
        result = group([piece(0, 0, 0)], [piece(0, 1, 1)])
        self.assertEqual(result["closed_J"], 1)
        self.assertEqual(result["upper_J"], 0)
        self.assertEqual(result["trial_only_lower_J"], 1)

    def test_nested(self):
        result = group([piece(0, .5, .5)], [piece(0, .25, .75), piece(1, .5, .5)])
        self.assertEqual(result["upper_J"], 1)
        self.assertIsNone(result["witness"])
        self.assertEqual(result["trial_only_lower_J"], 1)
