from fractions import Fraction as Q
import unittest

from benchmarks.shoe_registration_flow import sweep


def path(i, y):
    return dict(piece=i, fraction=[0, 1], source_bin=i, shoe_yz_m=[0, 0],
                nodes=[0, 1], bary=[[1-y, 0, 0], [y, 0, 0]], shoe_J=1, platen_J=0,
                rate=[(0, 1, 1, 1)])


class Registration(unittest.TestCase):
    def test_opposite_offsets(self):
        d = Q(.01)/4
        a, b = [path(0, .75), path(1, .25)], [path(0, .5), path(1, .5)]
        out = sweep(a, b, d/2, 0, (-d, d), 2)
        self.assertEqual(out["independent_J"], [2, 2])
        self.assertEqual(out["maximum_J"], [1, 1])
        self.assertEqual(out["minimum_J"], [0, 0])

    def test_singleton_and_sign(self):
        d = Q(.01)/4
        a, b = [path(0, .75)], [path(0, .5)]
        out = sweep(a, b, 0, 0, (d, d), 1)
        self.assertEqual(out["minimum_J"], [1, 1])
        self.assertEqual(sweep(b, a, 0, 0, (d, d), 1)["maximum_J"], [0, 0])
        self.assertEqual(sweep(a, b, d, 0, (0, 2*d), 1)["minimum_J"], [1, 1])
        with self.assertRaises(ValueError):
            sweep(a, b, d, 0, (d, 0), 1)
