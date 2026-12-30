from copy import deepcopy
from fractions import Fraction as Q
import unittest

from benchmarks.pulse_prefix import compare, inputs
from os_physics._pulse_windows import _adjoint


class PrefixReuse(unittest.TestCase):
    def test_periodic_and_varying(self):
        for pattern, prepared, propagated in (("repeat", 2, 7), ("vary", 4, 10)):
            row = compare(2, pattern)
            self.assertEqual(row["equal_prefixes"], 4)
            self.assertEqual(row["direct"]["prepared"], 10)
            self.assertEqual(row["reuse"]["prepared"], prepared)
            self.assertEqual(row["reuse"]["propagated"], propagated)

    def test_zero_terminal_gain_keeps_history(self):
        args = inputs(3, "skip")
        args[-1][0] = Q()
        radii = _adjoint(*args)
        self.assertEqual(radii, _adjoint(*args, reuse=False))
        self.assertEqual(radii[:4], [0]*4)
        self.assertGreater(radii[4], 0)
        self.assertEqual(radii[5], radii[4])

    def test_change_heat_and_operator(self):
        C, initial, segments, groups, gates, gains = inputs(2, "repeat")
        segments[2] = deepcopy(segments[0])
        segments[2]["impulses_J"] = [[3, -2]]
        args = C, initial, segments, groups, gates, gains
        counts = {}
        original = _adjoint(*args, counts=counts)
        self.assertEqual(counts["prepared"], 2)
        self.assertEqual(original, _adjoint(*args, reuse=False))
        segments[2]["conductance_W_K"][0][0] += 2**-26
        altered = _adjoint(*args, counts=counts)
        self.assertEqual(counts["prepared"], 3)
        self.assertEqual(altered, _adjoint(*args, reuse=False))
        self.assertNotEqual(altered[-1], original[-1])
