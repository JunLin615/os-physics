import unittest

import numpy as np

from benchmarks.fin_causal import history
from benchmarks.fin_memory import C, M, RHO, cover, memory, transfer


class InitialProfile(unittest.TestCase):
    def test_irregular_slope_jumps(self):
        t = np.array([0., .21, .41, .61, 1., 10., 50., 801.63])
        a = np.cos(t)+.3
        d = .0078
        y, m, start = history(t, a, d, 15.)
        alpha = 15/(RHO*C)
        np.testing.assert_allclose(transfer(t, a, d, alpha), (y, m), atol=1e-10)
        np.testing.assert_allclose(memory(t, d, alpha), start)

    def test_finite_rod_mode(self):
        t = np.array([0., .2, .41, 1., 5., 30., 120., 500.])
        d, H, alpha = .0077, .142, 15/(RHO*C)
        # Homogeneous Dirichlet at zero, Neumann at H.
        q = 7.5*np.pi/H
        b = .5*np.sin(q*d)*np.exp(-alpha*(q*q+M*M)*t)
        self.assertTrue(np.all(abs(b) <= .5*memory(t, d, alpha)))
        run = (t, np.zeros_like(t), b)
        other = (t, np.zeros_like(t), -b)
        self.assertAlmostEqual(cover([run, other], cells=2)["min_floor_K"], 0.)
        self.assertGreater(cover([run, other], cells=2, initial_K=0.)["min_floor_K"], .1)

    def test_allowances(self):
        t = np.array([0., .2, .41, 250., 500.])
        a = np.zeros_like(t)
        b = np.array([0., 0., 0., 1., -1.])
        runs = [(t, a, b)]*2
        self.assertGreater(cover(runs, cells=2)["min_floor_K"], .4)
        self.assertEqual(cover(runs, cells=2, far_K=1.)["min_floor_K"], 0.)
        with self.assertRaises(ValueError):
            cover(runs, near_K=-.1)
