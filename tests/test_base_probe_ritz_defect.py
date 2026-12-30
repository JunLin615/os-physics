import unittest

import numpy as np

from benchmarks.base_probe_ritz_defect import defects, study


class EquationDefect(unittest.TestCase):
    def test_scalar_channels(self):
        def check(square=4., modal=1., projection=1.):
            return defects(np.eye(1), 4*np.eye(1), np.ones(1), np.ones((1, 2)),
                           np.array([0., 2.]), np.array([square]), np.eye(1), .25,
                           np.full((2, 1), modal), np.array([projection]))

        self.assertEqual(check()["estimate_m"], 0.)
        self.assertAlmostEqual(check(modal=.5)["force_m"], .5)
        self.assertAlmostEqual(check(projection=.5)["projection_m"], .25)
        self.assertAlmostEqual(check(square=1.)["modes_m"], 3*2.25)
        with self.assertRaises(ValueError):
            check(square=0.)

    def test_perturbed_oscillators(self):
        # Independent undamped step response, mixing a nearly repeated pair.
        t = np.linspace(0., 2., 501)
        w = np.array([2., 2.0001, 5.])
        B = np.array([[.6, .8], [-.8, .6], [.0001, -.0002]])
        f, read = np.array([1., -.4, .0001]), np.array([.5, 1., 2.])
        q = np.array([4., 4.])
        result = defects(np.eye(3), np.diag(w*w), read, np.stack([f, f], axis=1),
                         np.array([0., 2.]), q, B, 0., np.stack([f @ B]*2), read @ B)
        truth = (1-np.cos(np.outer(t, w))) @ (f*read/w**2)
        trial = (1-np.cos(np.outer(t, np.sqrt(q)))) @ ((f @ B)*(read @ B)/q)
        self.assertGreater(abs(trial-truth).max(), 1e-6)
        self.assertLess(abs(trial-truth).max(), result["estimate_m"])

    def test_patch(self):
        self.assertLess(study(2)["estimate_m"], 1e-10)
