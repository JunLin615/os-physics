import unittest

import numpy as np
from scipy.optimize import linprog

from benchmarks.panel_drift import threshold


def independent(x, y, a, b, tol=.05, error=.00025):
    # Variables are two gains per hypothesis, two offsets, and jump cap.
    rows = np.array([[x[0], 0, -y[0], 0, 1, -1, 0],
                     [x[1]-x[2], x[2], y[2]-y[1], -y[2], 1, -1, 0]])
    jumps = np.array([[1, -1, 0, 0, 0, 0, -1], [-1, 1, 0, 0, 0, 0, -1],
                      [0, 0, 1, -1, 0, 0, -1], [0, 0, -1, 1, 0, 0, -1]])
    return linprog([0]*6+[1], np.vstack((rows, -rows, jumps)), [2*error]*4+[0]*4,
                   bounds=[(1-tol, 1+tol)]*4+[a, b, (0, 2*tol)])


class Drift(unittest.TestCase):
    def test_possible_jump(self):
        rng = np.random.default_rng(778)
        for i in range(40):
            x = rng.uniform(.05, 1., 3)
            y = x*rng.uniform(.85, 1.15, 3)
            args = (x, y, (-.0002, .0001), (-.0003, .0002))
            answer = threshold(*args, .05, .00025)
            lp = independent(*args)
            self.assertIn(lp.status, (0, 2))
            self.assertEqual(answer["always_separate"], not lp.success)
            if lp.success:
                self.assertAlmostEqual(answer["first_overlap"][0], lp.fun, places=9)

    def test_static_gain(self):
        zero = [0, 0]
        self.assertEqual(threshold([1, 2, 1], [1, 2, 1], zero, zero, 0., 0.)["first_overlap"], [0., 0.])
        self.assertTrue(threshold([1, 2, 1], [1, 2.5, 1], zero, zero, .05, 0.)["always_separate"])
