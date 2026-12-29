from itertools import product
import unittest

import numpy as np

from os_physics.thermal_slopes import solve, _chain


class SharedSlopes(unittest.TestCase):
    def test_graph(self):
        weights = np.random.default_rng(107).uniform(size=(4, 3, 3))
        totals = [sum(weights[i, a, b] for i, (a, b) in enumerate(zip(p, p[1:])))
                  for p in product(range(3), repeat=5)]
        for flag, op in ((True, min), (False, max)):
            value, path = _chain(weights, flag)
            self.assertEqual(value, op(totals))
            self.assertEqual(value, sum(weights[i, a, b] for i, (a, b)
                                        in enumerate(zip(path, path[1:]))))

    def test_shared_middle(self):
        # The middle rate cannot be both -8 and +8. One interval
        # attains 319+8t(1-t), with hot length sqrt(1/2).
        for sign, key in ((1, "maximum"), (-1, "minimum")):
            row = solve([0, 1, 2], [320-sign]*3, [0]*3, 320, 8)
            lo, hi = row[key]["duration_s"]
            duration = 2**-.5 if sign == 1 else 2-2**-.5
            self.assertLessEqual(lo, duration)
            self.assertGreaterEqual(hi, duration)
            self.assertLess(hi-lo, .052)
            witness = row[key]["witness"]
            self.assertEqual(witness["rates_K_s"][::2], [8*sign, -8*sign])

    def test_constant_and_invalid(self):
        row = solve([0, .5], [310]*2, [0]*2, 320, 0, error_K=11, panels=1)
        self.assertEqual(row["maximum"]["duration_s"], [.5, .5])
        self.assertEqual(row["minimum"]["duration_s"], [0, 0])
        with self.assertRaises(ValueError):
            solve([0, 1], [1, 1], [0, 0], 2, 8)
