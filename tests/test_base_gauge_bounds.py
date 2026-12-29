import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.base_gauge_bounds import audit, difference_gain


class GaugeBounds(unittest.TestCase):
    def test_signed_kernel(self):
        a, b = np.array([.04,.08]), np.array([.01,.025,.04])
        for tau in (.003, .02, .5):
            def value(t, grid):
                return np.mean(np.where(grid >= t, np.exp((t-grid)/tau)/tau, 0.))
            mass = quad(lambda t: abs(value(t,a)-value(t,b)), 0., .08,
                        points=np.union1d(a,b))[0]
            self.assertAlmostEqual(difference_gain(a,b,tau), mass)
            self.assertEqual(difference_gain(a,a,tau), 0.)
        with self.assertRaises(ValueError):
            difference_gain([], b, .01)

    def test_decision(self):
        for steps, decision in ((32, "unresolved"), (200, "within")):
            row = audit(steps)
            self.assertLess(abs(row["error"]), row["interpolation_bound"])
            self.assertGreater(abs(row["estimate"])+row["separate_bound"], row["limit"])
            self.assertEqual(row["decision"], decision)
        self.assertEqual(audit(200, limit=3e-6)["decision"], "exceeds")
