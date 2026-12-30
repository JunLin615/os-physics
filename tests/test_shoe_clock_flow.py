from collections import defaultdict
from fractions import Fraction as Q
import unittest

from benchmarks.shoe_clock_flow import evidence, inherit, retime
from benchmarks.shoe_inherited import key, propagate
from benchmarks.shoe_work_locations import controls
from benchmarks.shoe_work_rates import minimum


def path(leg, c=0, l=1):
    return dict(piece=leg, fraction=[0, 1], nodes=[0, 1], source_bin=leg, shoe_yz_m=[0, 0],
                bary=[[1-c, -l, 0], [c, l, 0]], shoe_J=1, platen_J=0,
                rate=[(0, 1, 1, 1)])


class ClockFlow(unittest.TestCase):
    def test_opposite_motion(self):
        a, b = path(0), path(0, 1, -1)
        result = evidence([a], [b], 0, 1)
        self.assertEqual(result["time_only_J"], [1, 1])
        self.assertEqual(result["position_only_upper_J"], 1)
        self.assertEqual(result["joint"]["matched_J"], [0, 0])
        self.assertEqual(evidence([a], [b], Q(.01)/2, 2)["joint"]["matched_J"], [.5, .5])

    def test_adjacent_legs(self):
        a, b = path(1), path(0)
        width = Q(.01)
        for lag, expected in [(0, 0), (Q(1, 2), .5), (1, 1), (2, 0)]:
            for first, second, delay in ((a, b, lag), (b, a, -lag)):
                result = evidence([first], [second], width, 0, lag=delay)
                self.assertEqual(result["time_only_J"], [expected, expected])
                self.assertEqual(result["joint"]["matched_J"], [expected, expected])
                self.assertEqual(result["position_only_upper_J"], 1)
        self.assertEqual(evidence([a], [b], 0, 0, lag=Q(1, 2),
                                  shift=width/2)["joint"]["matched_J"], [0, 0])
        self.assertEqual(evidence([a], [b], 0, 0, lag=Q(1, 2),
                                  shift=-width/2)["joint"]["matched_J"], [.5, .5])

    def test_quadratic_and_mass(self):
        row = dict(path(3), bary=[[1, -1, 1], [0, 1, 2]], rate=[(0, .5, 1, 3)])
        for lag in (Q(1, 2**80), Q(-1, 3)):
            out = retime(row, lag, 1)
            self.assertEqual(controls(out, *out["fraction"]), controls(row, Q(), Q(1)))
            self.assertEqual(minimum(out["rate"], out["rate"]), 1)
        with self.assertRaises(ValueError):
            retime(path(4), 0, 0)

    def test_inherited_entry(self):
        rows = [dict(path(i), initial_Pa=[s, 0.], change_Pa=[v, 0.], cap_Pa=[1., 1.],
                     leg=i, stiffness_Pa_m=1., interval=[0, 1])
                for i, (s, v) in enumerate(((0., 2.), (1., 2.), (.5, 1.)))]
        lookup = {key(r["shoe_yz_m"], r["leg"], r["nodes"], r): [item]
                  for r, item in zip(rows, propagate(rows))}
        flags = defaultdict(set)
        pulses = [dict(r, chord=r, work_J_m2=1.) for r in rows]
        result = list(inherit(pulses, lookup, 1, flags))
        self.assertEqual(flags["components"], {(1, 2)})
        self.assertEqual(len(result), 3)
        with self.assertRaises(ValueError):
            list(inherit(pulses, {}, 0, flags))
