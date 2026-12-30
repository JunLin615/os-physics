from fractions import Fraction as Q
import unittest

from benchmarks.shoe_clock_flow import evidence
from benchmarks.shoe_lag_interval import sweep


def path(piece, c=0, leg=0):
    return dict(piece=piece, fraction=[0, 1], nodes=[0, 1], source_bin=leg, shoe_yz_m=[piece, 0],
                bary=[[1-c, -.5, 0], [c, .5, 0]], shoe_J=1, platen_J=0,
                rate=[(0, 1, 1, 1)])


class LagInterval(unittest.TestCase):
    def test_conflicting_clocks(self):
        left, right = [path(0), path(1, .25)], [path(0, .25), path(1)]
        for i in range(2):
            self.assertEqual(sweep([left[i]], [right[i]], 0, 0, [-1, 1],
                                   divisions=4)["maximum_J"][0], .5)
        result = sweep(left, right, 0, 0, [-1, 1], divisions=8)
        self.assertEqual(result["maximum_J"], [.5, .75])
        self.assertEqual(result["witness_legs"], "-1/2")
        self.assertEqual(result["cells"][3]["upper_J"], 0)

    def test_cross_leg_delay(self):
        left, right = [path(0, leg=1), path(1)], [path(0), path(1, leg=1)]
        self.assertEqual(sweep(left, right, 0, 1, [-1, 1])["maximum_J"], [1, 2])
        self.assertEqual(sweep(left, right, 0, 1, [-1, 1], divisions=2)["maximum_J"], [1, 1])

    def test_quadratic_panels_against_fixed_delay(self):
        left = [dict(path(0), rate=[(0, .5, 0, 3), (.5, 1, 2, 0)])]
        right = [dict(path(0), bary=[[1, -1, 1], [0, 1, 2]], rate=[(.25, 1, 2, 0)])]
        eps, shift = Q(.001), Q(-.002)
        result = sweep(left, right, eps, 4, [-1, 1], shift=shift, divisions=4)
        for cell in result["cells"]:
            a, b = map(Q, cell["lag_legs"])
            for i in (1, 2, 4):
                lag = a+(b-a)*i/5
                fixed = evidence(left, right, eps, 8, lag=lag, shift=shift)
                self.assertLessEqual(fixed["joint"]["matched_J"][0], cell["upper_J"])

    def test_invalid(self):
        for delays, count in (([1, 0], 1), ([0, 0], 0)):
            with self.assertRaises(ValueError):
                sweep([], [], 0, 0, delays, divisions=count)
        with self.assertRaises(ValueError):
            sweep([dict(path(0), bary=[[0, 0, 0], [0, 1, 0]])], [], 0, 0, [-1, 1])

    def test_nonuniform_near_zero(self):
        # Overlap requires lag exactly 2*c. A sign split alone misses
        # the only positive match, even though the ceiling retains it.
        lag = Q(1, 2**36)
        left, right = [path(0)], [path(0, lag/2)]
        coarse = sweep(left, right, 0, 0, [-1, 1], divisions=2)
        self.assertEqual(coarse["maximum_J"][0], 0)
        self.assertGreaterEqual(coarse["maximum_J"][1], 1-lag)
        fine = sweep(left, right, 0, 0, [-1, 1], divisions=2,
                     knots=[lag, -lag, 0, 2*lag, lag])
        self.assertEqual(fine["witness_legs"], str(lag))
        self.assertEqual(fine["maximum_J"][0], 1-lag)
        self.assertEqual(len(fine["cells"]), 5)
        for knot in (-2, -1, 1, 2):
            with self.assertRaisesRegex(ValueError, "knots"):
                sweep(left, right, 0, 0, [-1, 1], knots=[knot])
