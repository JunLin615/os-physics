from math import exp
import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_ramp_euler import check, scales, tail
from benchmarks.panel_transform import invert


class RampEuler(unittest.TestCase):
    def test_critically_damped_images(self):
        # M=K=1, alpha=beta=1. Primitive transform 1/(s^3 (1+s)^2).
        def exact(t):
            return t*t/2-2*t+3-(3+t)*exp(-t)
        for t in (.5, 1.5):
            shift = 2.
            periodic = sum(exp(-2*j*shift)*exact((2*j+1)*t) for j in range(30))
            for n in (4, 8, 12):
                value = invert(lambda s: 1/(s**3*(1+s)**2), t, n, shift)
                self.assertLess(abs(periodic-value), tail(t, n, shift, 1., 0., 1.))

    def test_consistent_mass_and_support(self):
        from os_physics.solid_modes import _quadratic_mass
        mass = csr_matrix(_quadratic_mass())
        x = np.ones(30)
        support = csr_matrix(np.outer(x, x))
        problem = dict(args=(mass, mass+support, mass, x, x, 2.), bulk=mass)
        data = scales(problem)
        # Single nonzero generalized eigenvalue for the rank-one support.
        eig = x @ np.linalg.solve(mass.toarray(), x)
        self.assertLessEqual(eig, data["support_per_s2"])
        self.assertAlmostEqual(eig/2, data["coefficient"], places=10)
        self.assertAlmostEqual(data["mass_ratio"], .25)

    def test_no_high_frequency_margin(self):
        with self.assertRaises(ArithmeticError):
            tail(1., 4, 10., 1., 1.e5, 1.)
        with self.assertRaises(ValueError):
            tail(1., 4, 10., 1., 0., 0.)
        with patch("benchmarks.fixture_ramp_euler.initial_problem", return_value=dict(unresolved="start")):
            self.assertEqual(check()["unresolved"], "start")
