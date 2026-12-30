import math
import unittest
from fractions import Fraction as Q

from benchmarks.shoe_continuity import audit, check


def chord(s, v=(1., 0.), a=1., b=1., leg=0):
    return dict(initial_Pa=s, change_Pa=v, cap_Pa=[a, b], leg=leg, fraction=[0., 1.])


class Continuity(unittest.TestCase):
    def test_stick_tie(self):
        left = chord((.25, 0.), (.25, 0.))
        right = chord((math.nextafter(.5, 1.), 0.))
        self.assertEqual(check(left, right, "fixed"), "excluded_stick")
        # Both increments at their upper rounding midpoints reach the tie.
        self.assertEqual(check(left, right), "overlap_stick")

    def test_turn_at_constant_cap(self):
        # tanh(1), sech(1) rounded independently.
        left = chord((0., 1.))
        right = chord((.7615941559557649, .6480542736638853))
        self.assertEqual(check(left, right, "fixed"), "overlap_slip")
        self.assertEqual(check(left, chord((0., 1.))), "excluded_slip")
        self.assertEqual(check(left, chord((0., .999))), "excluded_radius")

    def test_changing_cap(self):
        left = chord((0., 2.), a=2.)
        self.assertEqual(check(left, chord((.6, .8)), "fixed"), "overlap_slip")
        # Expanding cap. Exit t=2/3, rim normal (4/5,3/5).
        left = chord((0., 1.), (2., 0.), b=2.)
        h = Q(1, 3)*Q(5, 6)**2
        right = chord([float(2*t/(1+h*h)) for t in (1-h*h, 2*h)], a=2.)
        for mode in ("fixed", "stress", "all"):
            self.assertEqual(check(left, right, mode), "overlap_slip")

    def test_disk_and_transition(self):
        left, right = chord((.6, .8)), chord((0., 1.), leg=1)
        self.assertEqual(check(left, right, "fixed"), "outside_start")
        self.assertEqual(check(left, right, "stress"), "excluded_slip")
        right["cap_Pa"][0] = .8
        self.assertEqual(next(audit([left, right]))["all"], "changed_cap")
        right["fraction"][0] = .1
        self.assertEqual(next(audit([left, right]))["all"], "gap")

    def test_indeterminate(self):
        self.assertEqual(check(chord((0., 0.)), chord((1., 0.))), "uncertain_exit")
        self.assertEqual(check(chord((0., 0.), a=0.), chord((1., 0.))), "zero_cap")
        with self.assertRaises(ValueError):
            check(chord((math.nan, 0.)), chord((1., 0.)))
