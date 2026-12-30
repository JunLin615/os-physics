from types import SimpleNamespace
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_mass_residual import check, estimate


class PassiveExposure(unittest.TestCase):
    def setUp(self):
        self.m = csr_matrix([[1.]])
        self.zero = 0.*self.m
        self.probes = {"read": np.array([2.])}

    def test_load_residual(self):
        # Exact u=t-sin(t) for unit load ramp, reconstructed solution is zero.
        sol = SimpleNamespace(t=np.array([0., .3, .7, 1.]), sol=lambda t: np.zeros((2, len(t))))
        a, b = .4, .9
        target = (b*b-a*a+2*(np.cos(b)-np.cos(a)))/(b-a)
        out = estimate(sol, self.m, self.m, self.zero, np.ones(1), self.probes, 1., (a, b))["read"]
        self.assertGreater(target, 0.)
        self.assertGreater(out["radius_nrad"], target)
        self.assertEqual(out["radius_nrad"], out["energy_nrad"])

    def test_free_jump(self):
        # At physical t=1, jump 3 metres, then velocity 2 m/s.
        def motion(x):
            return np.array([np.where(x < .5, 0., 3+2*(2*x-1)), np.where(x < .5, 0., 4.)])
        sol = SimpleNamespace(t=np.array([0., .5, 1.]), sol=motion)
        out = estimate(sol, self.m, self.zero, self.zero, np.zeros(1), self.probes,
                       2., (.5, 2.))["read"]
        self.assertAlmostEqual(out["mean_nrad"], 16/3)
        self.assertAlmostEqual(out["jumps_nrad"], 16/3)
        self.assertAlmostEqual(out["radius_nrad"], 16/3)

    def test_kinematic_only(self):
        sol = SimpleNamespace(t=np.array([0., 1.]), sol=lambda t: np.array([t, np.zeros_like(t)]))
        out = estimate(sol, self.m, self.zero, self.zero, np.zeros(1), self.probes,
                       1., (0., 1.))["read"]
        self.assertAlmostEqual(out["kinematic_nrad"], 2.)
        self.assertAlmostEqual(out["energy_nrad"], 0.)
        with self.assertRaises(ValueError):
            check(tolerances=[0.])
