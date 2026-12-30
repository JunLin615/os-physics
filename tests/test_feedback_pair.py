import unittest

import numpy as np

from benchmarks.feedback_pair import absorbed, candidates, growth
from benchmarks.feedback_roots import problem, residual


class CoupledFilm(unittest.TestCase):
    def test_absorbed(self):
        _, beam, law = problem()
        for t in (300., 315., 342., 360.):
            self.assertAlmostEqual(60*absorbed(t, 1.)-t+300, residual(t, beam, law), places=11)

    def test_two_balances_and_growth(self):
        roots, excluded = candidates(.25, 600)
        self.assertGreater(excluded, 0)
        self.assertEqual(len(roots), 3)
        for pair, sign in zip(roots, (-1, 1, -1), strict=True):
            u, t = pair
            self.assertAlmostEqual(t-u, 60*absorbed(t, .25), places=10)
            self.assertAlmostEqual(2*u-t-300, 60*absorbed(u, .75), places=10)
            # Independent central difference of the complete heat rate.
            def rate(v):
                x, y, z = v
                q = [absorbed(x, .75)+(300+y+z-3*x)/60,
                     absorbed(y, .25)+(x-y)/60, (x-z)/60]
                return 120000*(np.array(q)-sum(q)/4)
            eq = np.array([u, t, u])
            h = .0001
            jac = np.column_stack([(rate(eq+d)-rate(eq-d))/(2*h) for d in h*np.eye(3)])
            expected = max(np.linalg.eigvals(jac).real)
            self.assertGreater(expected*sign, 0)
            self.assertLess(abs(expected-growth(pair, .25, h)), 1.e-5)

    def test_coarse(self):
        self.assertEqual(candidates(.25, 1), ([], 1))
        with self.assertRaises(ValueError):
            candidates(0, 3)
