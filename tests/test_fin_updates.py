from fractions import Fraction as F
from itertools import combinations
import math
import unittest

from benchmarks.fin_updates import held, limit, phase_range


class Refresh(unittest.TestCase):
    def test_common_shift(self):
        self.assertTrue(held([0, 0, 0], [0, 1, 2], grid=False))
        self.assertFalse(held([0, 0, 0], [0, 1, 2]))
        self.assertTrue(held([-7, 10], [-5, 12]))
        self.assertFalse(held([-7, 10], [-4, 10], grid=False))

    def test_all_phases(self):
        n = 6
        for k in range(1, 11):
            observed = set()
            for phase in range(-10, 1):
                missed = [math.ceil(F(i*k+phase, 11)) for i in range(n+1)]
                observed.add(tuple(i for i in range(1, n+1) if missed[i] != missed[i-1]))
            for count in range(n+1):
                for subset in combinations(range(1, n+1), count):
                    bounds = phase_range(n, subset)
                    possible = bool(bounds and bounds[0] < F(k, 11) < bounds[1])
                    self.assertEqual(possible, subset in observed)

    def test_period(self):
        self.assertEqual(limit(40, [])["slip_sup"], "1/40")
        self.assertIsNone(limit(4, [1,2,3,4])["period_sup_s"])
        for optional in ([2,3,7], [1,4,9,10], [3,4,8,9,10]):
            bounds = [phase_range(10, missed) for i in range(len(optional)+1)
                      for missed in combinations(optional, i)]
            self.assertEqual(F(limit(10, optional)["slip_sup"]), max(b[1] for b in bounds if b))

    def test_uniform_projection(self):
        from benchmarks.fin_updates import label_limit
        for k in range(6):
            for missed in combinations(range(1, 6), k):
                self.assertEqual(label_limit(list(range(0, 101, 20)), missed)["period_sup_s"],
                                 limit(5, missed)["period_sup_s"])

    def test_printed_projection(self):
        from benchmarks.fin_updates import label_limit
        ticks = [0, 20, 41, 61, 82, 102]
        case = label_limit(ticks, [])
        self.assertEqual(F(case["rate_inf_per_centisecond"]), F(4,102))
        self.assertGreater(case["period_sup_s"], limit(5, [])["period_sup_s"])
        with self.assertRaises(ValueError):
            label_limit([0, 22], [])
