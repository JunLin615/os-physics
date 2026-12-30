import unittest

import numpy as np
from scipy.optimize import linprog

from benchmarks.panel_drift import threshold


def linear_check(x, y, a, b, relative=.05, error=.00025):
    # Gain before the jump and signed increment for each hypothesis.
    read = np.column_stack((x[:2], x[2:], -np.array(y[:2]), -np.array(y[2:]),
                            np.ones(2), -np.ones(2), np.zeros(2)))
    post = np.array([[1, 1, 0, 0, 0, 0, 0], [0, 0, 1, 1, 0, 0, 0]])
    cap = np.zeros((4, 7))
    cap[:2, 1] = cap[2:, 3] = [1, -1]
    cap[:, -1] = -1
    return linprog([0]*6+[1], np.vstack((read, -read, post, -post, cap)),
                   [2*error]*4+[1+relative]*2+[relative-1]*2+[0]*4,
                   bounds=[(1-relative, 1+relative), (None, None)]*2+[a, b, (0, None)])


class Jump(unittest.TestCase):
    def test_both_readings_affected(self):
        rng = np.random.default_rng(685)
        for _ in range(60):
            x = rng.uniform(.1, 1., 4)
            y = x*rng.uniform(.92, 1.08, 4)
            args = x, y, [-.0003, .0001], [-.0002, .0002]
            check = linear_check(*args)
            answer = threshold(*args, .05, .00025)
            self.assertIn(check.status, (0, 2))
            self.assertEqual(answer["always_separate"], not check.success)
            if check.success:
                self.assertAlmostEqual(check.fun, answer["first_overlap"][0], places=9)

    def test_endpoints(self):
        for delayed in (lambda a: a, lambda a: [0., 0.]):
            x, y = [1., 2.], [1., 2.02]
            self.assertTrue(threshold(x+delayed(x), y+delayed(y), [0]*2, [0]*2,
                                      .05, 0.)["always_separate"])
