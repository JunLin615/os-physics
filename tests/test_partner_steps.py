import math
import unittest

import numpy as np

from benchmarks.shoe_partner_steps import advance


class StepCheck(unittest.TestCase):
    def test_two_nodes(self):
        # Unit capacities and conductance. Average rises linearly and the
        # difference obeys d'=2-2d, from zero, for one second.
        C = np.ones(2)
        K = np.zeros((2, 2))
        G = np.array([[1., -1.], [-1., 1.]])
        Q = np.array([2., 0.])
        old = np.zeros(2)
        args = C, K, G, Q, 1., old
        end, mean = advance(*args)
        delta = 1.-math.exp(-2.)
        self.assertAlmostEqual(end.sum(), 2.)
        self.assertAlmostEqual(end[0]-end[1], delta)
        self.assertAlmostEqual(mean.sum(), 1.)
        self.assertAlmostEqual(mean[0]-mean[1], 1.-delta/2)
        for n in (1, 2, 8):
            T, M = advance(*args, n)
            self.assertAlmostEqual(T[0]-T[1], 1.-(1.+2./n)**(-n))
            np.testing.assert_allclose(T+G @ M, Q, atol=1e-14)
        with self.assertRaises(ValueError):
            advance(*args, 0)
