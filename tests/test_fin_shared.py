import unittest

import numpy as np

from benchmarks.fin_shared import shared, common_floor
from benchmarks.fin_holdout import X, D, L
from benchmarks.fin_steady import profile_fit


class JointProfile(unittest.TestCase):
    def test_same(self):
        y = np.array([28., 12., 5., 2., 1., .3])
        for s in (0., .5, 1.):
            joint = shared(y, y-1., s, 0., 1.)
            self.assertAlmostEqual(joint["max_error_K"], profile_fit(y, s*.001)["max_error_K"])
            self.assertAlmostEqual(joint["objective_K"], joint["max_error_K"])

    def test_known_geometry(self):
        m = np.sqrt(4*(39.1085/3.74382)/D)
        x = X+np.array([.2, -.4, .3, .2, .3, -.1])*.001
        y = 25*np.cosh(m*(L-x))/np.cosh(m*L)
        floor = common_floor(y, 2*y-3)
        self.assertAlmostEqual(floor["error_K"], 0.)
        self.assertAlmostEqual(floor["second_fraction"], 2/3)
        bias = np.array([.05, 0., -.03, .01, .02, -.05])
        self.assertLess(shared(y+bias, 2*y-3+bias, .5, .05, 2.)["max_error_K"], 1e-9)
        self.assertGreater(shared(y+bias, 2*y-3+bias, .5, 0., 2.)["max_error_K"], .01)

    def test_scale_free_bound(self):
        a = np.arange(6.)
        b = a**2
        f = common_floor(a, b)
        z = np.linspace(0, 1, 10001)[:, None]
        mesh = np.min(np.ptp((1-z)*b-z*a, axis=1))/2
        self.assertTrue(mesh-.002 < f["error_K"] <= mesh+1e-12)
        with self.assertRaises(ValueError):
            shared(a, b, .5, -.01, 1.)
