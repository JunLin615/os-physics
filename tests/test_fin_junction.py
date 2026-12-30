import unittest

import numpy as np
from scipy.optimize import linprog

from benchmarks.fin_junction import remap, study
from os_physics.type_t import solve


class ReferenceCurves(unittest.TestCase):
    def test_nonunique_reference(self):
        t = np.arange(4.)
        y = np.array([-.4, .25, .25, 12.])
        runs = [(t, y, -y)]
        for terminal in (0., 25., 30.):
            (times, a, b), = remap(runs, terminal)
            self.assertIs(t, times)
            for u, original in ((a, y), (b, -y)):
                restored = [solve(reference_C=terminal, compensation_C=0.,
                                  hot_C=float(x+terminal))["indicated_C"] for x in u]
                np.testing.assert_allclose(restored, original, atol=1e-10)
        self.assertGreater(abs(a[-1]-y[-1]), .5)

    def test_affine_against_direct_fit(self):
        t = np.arange(51.)
        x = np.linspace(-.1, 13., len(t))
        runs = [(t, x, x)]
        (_, y, _), = remap(runs, 25.)
        bounds = study(runs, 25.)["channels"][0]
        A = np.c_[x, np.ones_like(x)]
        fit = linprog([0., 0., 1.], np.c_[np.vstack((A, -A)), -np.ones(2*len(t))],
                      np.r_[y, -y], bounds=(None, None))
        self.assertTrue(fit.success)
        self.assertLessEqual(bounds["affine_floor_K"], fit.fun+1e-9)
        self.assertGreaterEqual(bounds["affine_upper_K"], fit.fun-1e-9)
        with self.assertRaises(ValueError):
            study([(t, t*0, x)], 25.)
