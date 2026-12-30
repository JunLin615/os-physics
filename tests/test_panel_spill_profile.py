from fractions import Fraction as F
import unittest

import numpy as np

from benchmarks.panel_heater_spill import patch_limits, spill_energy


class PatchPower(unittest.TestCase):
    def test_uniform_or_one_sided_contact(self):
        uniform, = patch_limits(.51, 5000)
        self.assertEqual(uniform[:2], (F(1, 20),)*2)
        high, low = patch_limits(.51, 10000)
        self.assertEqual(high[:2], (0, F(1, 10)))
        self.assertGreater(high[-1], low[-1])
        self.assertEqual(patch_limits(-.51, 10000)[1][-1], high[-1])
        self.assertGreaterEqual(spill_energy(.51, 9000), spill_energy(.51))
        with self.assertRaises(ValueError):
            patch_limits(.51, 4999.)

    def test_all_discrete_shifts_against_relaxed_network(self):
        # Five equal cells per quarter, each either empty or at peak.
        from itertools import combinations
        g = np.repeat([1.51, .49], 5)*.02
        matrix = np.diag(np.r_[.001+g, .01+sum(g)])
        matrix[:-1, -1] = matrix[-1, :-1] = -g
        inverse = np.linalg.inv(matrix)
        for active in (4, 5, 8, 10):
            best = 0
            for indices in combinations(range(10), active):
                load = np.zeros(11)
                load[list(indices)] = .1/active
                load[-1] = -.1
                best = max(best, load@inverse@load)
            self.assertAlmostEqual(best, float(spill_energy(.51, 50000/active)))
