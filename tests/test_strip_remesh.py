import math
import unittest

import numpy as np

from benchmarks.shoe_strip_remesh import _deposit, _modes, _window, compare


class Remesh(unittest.TestCase):
    def test_linear_precision(self):
        axis = np.array([0., .2, .7, 1.])
        for width in (.01, .2, .35, 1.):
            weights = _window(axis, width)
            self.assertAlmostEqual(weights.sum(), 1.)
            self.assertAlmostEqual(weights @ axis, width/2)
        source = np.array([0., .1, 1.])
        energy = np.array([1., 2., 3.])
        load = _deposit(axis, source, energy)
        self.assertAlmostEqual(load.sum(), energy.sum())
        self.assertAlmostEqual(load @ axis, energy @ source)
        with self.assertRaisesRegex(ValueError, "uncovered"):
            _deposit(axis, source+.01, energy)

    def test_uniform_chain(self):
        n = 16
        q, V = _modes(np.linspace(0., 1., n+1))
        np.testing.assert_allclose(q, 2*n*np.sin(np.arange(n+1)*math.pi/(2*n)), atol=1e-12)
        mass = np.ones(n+1)/n
        mass[[0, -1]] /= 2
        np.testing.assert_allclose(V.T @ (mass[:, None]*V), np.eye(n+1), atol=1e-13)

    def test_local_vs_face(self):
        full = compare(16, 2., width_m=.01)
        self.assertAlmostEqual(full["half_space_K"], 200*full["total_J"]/math.sqrt(math.pi),
                               delta=1e-15)
        coarse, fine = compare(2), compare(64, 2.)
        for row in (coarse, fine):
            self.assertLess(abs(row["residual_J"]), 1e-19)
            self.assertLess(abs(row["residual_Jm"]), 1e-22)
            self.assertTrue(row["pair_exceeded"])
        self.assertGreater(fine["half_space_K"], 2.8*coarse["half_space_K"])
        self.assertAlmostEqual(fine["half_space_K"], .00103623, delta=5e-7)
