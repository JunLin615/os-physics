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
