from itertools import combinations
import unittest

from benchmarks.fin_stagger import slowest
from benchmarks.fin_updates import limit


class Stagger(unittest.TestCase):
    def test_subsets(self):
        for n in range(1, 8):
            for count in range(n+1):
                for allowed in combinations(range(1,n+1), count):
                    self.assertEqual(slowest(n, allowed)["period_sup_s"],
                                     limit(n, allowed)["period_sup_s"], (n, allowed))

    def test_rare_skips(self):
        result = slowest(4008, [417,2514])
        self.assertEqual(result["spacing_inf"], "2096")
        self.assertEqual(result["limiting_misses"], [417,2514])
        with self.assertRaises(ValueError):
            slowest(3, [0])

    def test_shared_period_different_phases(self):
        from fractions import Fraction as F
        from benchmarks.fin_stagger import shared
        from benchmarks.fin_updates import phase_range
        from itertools import product
        for options in ([[1,4], [1,2,5]], [[1,3,5], [2,4]], [[], [1,2,3,4,5]]):
            ranges = []
            for allowed in options:
                values = [phase_range(5, seq) for i in range(len(allowed)+1)
                          for seq in combinations(allowed, i)]
                ranges.append([x for x in values if x])
            highest = max(min(a[1],b[1]) for a,b in product(*ranges)
                          if max(a[0],b[0]) < min(a[1],b[1]))
            out = shared([(5, opts) for opts in options])
            self.assertEqual(F(out["spacing_inf"]), 1/highest)
            q = F(out["example_spacing"])
            for phase, allowed, skips in zip(out["example_first"], options, out["example_misses"]):
                misses = [int(F(phase)+i*q)+1 for i in range(5) if F(phase)+i*q < 5]
                self.assertEqual(misses, skips)
                self.assertTrue(set(skips) <= set(allowed))
