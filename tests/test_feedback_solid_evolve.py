import unittest

import numpy as np

from benchmarks.feedback_solid_follow import follow
from benchmarks.feedback_solid_evolve import advance, check


class PrismPulse(unittest.TestCase):
    def test_midpoint_recurrence(self):
        h, c = np.array([[3.]]), np.array([[2.]])
        source = lambda x: x+2.
        for n in (1, 4, 8):
            end, row = advance(np.array([3.]), h, c, source, 1., n, budget=40)
            exact = 1+2*((2*n-1)/(2*n+1))**n
            self.assertAlmostEqual(end[0], exact, delta=1e-11)
            self.assertLess(abs(row["balance_J"]), 1e-12)
        with self.assertRaisesRegex(RuntimeError, "unresolved"):
            advance(np.array([3.]), h, c, source, 1., 1, budget=1)

    def test_both_signs(self):
        row = follow(2, 1, 2, .2, 300.5)
        result = check(row, counts=(4,))
        self.assertLess(result["linear_gain"], 1.)
        for path in result["paths"]:
            self.assertAlmostEqual(path["gain"], result["linear_gain"], delta=.001)
            self.assertLess(abs(path["balance_J"]), 1e-16)
