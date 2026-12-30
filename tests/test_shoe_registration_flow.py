from fractions import Fraction as Q
import unittest

from benchmarks.shoe_registration_flow import maximize, sweep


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

    def test_cover(self):
        d = Q(.01)/4
        a, b = [path(0, .75), path(1, .25)], [path(0, .5), path(1, .5)]
        initial = maximize(a, b, d/2, 0, (-d, d), 0)
        self.assertEqual(initial["maximum_J"], [1, 2])
        refined = maximize(a, b, d/2, 0, (-d, d), 5)
        self.assertEqual(refined["maximum_J"], [1, 1])
        self.assertEqual(refined["witness_m"], str(-d))
        self.assertEqual([r["offset_m"] for r in refined["cover"]],
                         [[str(-d), "0"], ["0", str(d)]])

    def test_interior(self):
        d = Q(.01)/4
        a, b = [path(0, .75)], [path(0, .5)]
        self.assertEqual(maximize(a, b, 0, 0, (0, 2*d), 0)["maximum_J"], [0, 1])
        row = maximize(a, b, 0, 0, (0, 2*d), 1)
        self.assertEqual(row["maximum_J"], [1, 1])
        self.assertEqual(row["witness_m"], str(d))
        self.assertEqual(maximize(a, b, 0, 0, (d, d), 2)["maximum_J"], [1, 1])

    def test_invalid_budget(self):
        for splits in (False, -1, .5):
            with self.assertRaises(ValueError):
                maximize([], [], 0, 0, (0, 1), splits)
