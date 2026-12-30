from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_staggered import CROSS, ORIGINAL, evaluate
from benchmarks.base_probe_staggered_bound import drive, study as bound
from benchmarks.base_probe_staggered_clock import study as clock


class CrossPulse(unittest.TestCase):
    def test_distinct_load_and_free_memory(self):
        self.assertEqual(drive(Q(1, 125), CROSS), (Q(-4, 5), Q(-9, 20)))
        self.assertNotEqual(drive(Q(1, 125)), drive(Q(1, 125), CROSS))
        reduced, full, discrepancy = evaluate(2, 9, pulse=CROSS)
        self.assertLess(discrepancy, 1e-16)
        self.assertGreater(np.max(abs(reduced-full)), 1e-10)
        self.assertEqual(ORIGINAL.initial_nm, (40, -25))

    def test_clock_only_uses_matching_gates(self):
        data = bound(2, 1, 2, average=True, pulse=CROSS)
        with self.assertRaises(ValueError):
            clock(data, 50)
        base, shifted = [clock(data, us, pulse=CROSS) for us in (0, 50)]
        for initial, moved, source in zip(base["rows"], shifted["rows"], data["rows"], strict=True):
            for j, axis in enumerate("yz"):
                self.assertEqual(initial[axis]["lower_m"], source["best_lower_m"][j])
                self.assertEqual(initial[axis]["upper_m"], source["best_upper_m"][j])
                self.assertLess(Q(moved[axis]["lower_m"]), Q(initial[axis]["lower_m"]))
                self.assertGreater(Q(moved[axis]["upper_m"]), Q(initial[axis]["upper_m"]))
