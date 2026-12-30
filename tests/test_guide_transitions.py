from fractions import Fraction as Q
from itertools import product
import unittest

import numpy as np

from benchmarks.guide_stripes import front_intervals, stripes


class MixedStrips(unittest.TestCase):
    def test_packing(self):
        for states in product([False, True], repeat=6):
            # With price 1 and gap 1/6 each state must occur at least
            # twice. Equality with the gap does not exclude a constant.
            rows = [(0, Q(1, 6), state, Q(1)) for state in states]
            result = front_intervals(rows, Q(1, 6))
            self.assertEqual(bool(result), 2 <= sum(states) <= 4)
            for a, b in result:
                local = states[int(6*a):int(6*b)]
                self.assertGreaterEqual(min(sum(local), len(local)-sum(local)), 2)

    def test_two_fronts(self):
        rows = [(0, Q(1, 5), state, Q(1)) for state in [0, 0, 1, 1, 0]]
        self.assertEqual(front_intervals(rows, Q()),
                         [[Q(1, 5), Q(3, 5)], [Q(3, 5), Q(1)]])

    def test_tangent_and_crossing(self):
        def mixed(slope, gap):
            end = np.array([Q(1), Q(slope)])
            panels = [(Q(1), end, end, None)]
            return stripes(panels, gap, [], [1], 3, include_fronts=True)[0]["mixed_intervals"]
        self.assertEqual(mixed(0, Q()), [])
        self.assertEqual(mixed(0, Q(1, 100)), [])
        self.assertEqual(mixed(1, Q()), [[Q(3, 8), Q(3, 4)]])
