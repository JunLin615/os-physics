from fractions import Fraction as Q
import unittest

from benchmarks.bath_root_check import partial


class Partial(unittest.TestCase):
    def test_partial_feasible(self):
        # Two independent springs, one remains open. Bound permits low loads.
        free = [(Q(0), Q(1)), (Q(0), Q(-1))]
        row = partial(free, free, Q(1), Q(1), Q(2), 4)
        self.assertTrue(row["unresolved"])
        self.assertEqual(row["unresolved"][0]["compression_upper_N"], 2.)

    def test_late_switch(self):
        # Detached overtravel starts only after F=3 and the final point
        # joins at 3.1, so the small free excess cannot sustain that force.
        free = [(Q(1), Q(-3)), (Q(1), Q(-31, 10))]
        row = partial(free, free, Q(1), Q(1), Q(2), 5)
        self.assertFalse(row["unresolved"])
        self.assertEqual(row["cuts"], 4)
        self.assertEqual(len(row["excluded_by_force"]), 2)
        for r in row["excluded_by_force"]:
            self.assertLess(r["compression_upper_N"], .051)
