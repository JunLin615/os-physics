import unittest

import numpy as np
from scipy.optimize import linprog

from benchmarks.panel_pair import separation


class Pairs(unittest.TestCase):
    def test_same_gain(self):
        result = separation([1, 1], [.75, 1.25], [0, 0], [0, 0], .25, 0., fixed_second=True)
        self.assertTrue(result["separated"])
        self.assertEqual(result["gap_K"], [.25, .25])
        self.assertFalse(separation([1, 1], [1.5, 1.5], [0, 0], [0, 0], 0., .25)["separated"])

    def test_independent_feasibility(self):
        rng = np.random.default_rng(35)
        for fixed in (True, False):
            for _ in range(20):
                x, y = rng.normal(size=(2, 2))
                y = x+.3*y
                l, r = [-.1, .05], ([0., 0.] if fixed else [-.05, .2])
                row = separation(x, y, l, r, .2, .05, fixed_second=fixed)
                A = np.column_stack([x, -y, np.ones(2), -np.ones(2)])
                bounds = [(.8, 1.2), (1, 1) if fixed else (.8, 1.2), l, r]
                lp = linprog(np.zeros(4), np.vstack((A, -A)),
                             np.full(4, .05 if fixed else .1), bounds=bounds)
                self.assertIn(lp.status, (0, 2))
                self.assertEqual(row["separated"], not lp.success)
