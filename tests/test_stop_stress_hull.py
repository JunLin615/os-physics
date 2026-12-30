import unittest

import numpy as np

from benchmarks.stop_stress import study as single, W
from benchmarks.stop_stress_hull import _switch, study


class StressHull(unittest.TestCase):
    def test_cross_terms(self):
        # Both endpoints in parameter space have zero complementarity
        # product. Their midpoint has both pressure and slack.
        d = np.array([[[1.], [1.]], [[-1.], [-1.]]])
        self.assertAlmostEqual(_switch(d, np.array([1.]))[0]/W**2, .25)

    def test_interior_integrals(self):
        rng = np.random.default_rng(602)
        d = rng.uniform(-1., 1., (3, 4, 5))
        beta = 1/(2*np.arange(3)+1)
        bound = _switch(d, beta)
        g, w = np.polynomial.legendre.leggauss(3)
        for weights in rng.dirichlet(np.ones(3), size=20):
            p, h = [np.tensordot(weights, np.maximum(sign*d, 0.), axes=1) for sign in (1, -1)]
            total = np.zeros(3)
            for t, weight in zip((g+1)/2, w/2):
                s = (t+beta*t*(t-1))[:, None]
                q = (1-s)*p[:-1]+s*p[1:]
                slack = (1-s)*h[:-1]+s*h[1:]
                total += weight*W**2*(q*slack).mean(axis=1)
            self.assertTrue((total <= bound).all())

    def test_single(self):
        model = single(3, 16, 12, -.35, .4, .05)
        hull = study([[.4, -.35, .05]], 3, 16, 12)
        for key in ("impulse_N_s", "offset_m", "tail_impulse_upper_N_s"):
            np.testing.assert_allclose(hull[key], model[key])

    def test_opposite_p1_controls(self):
        hull = study([[.5, -.27, 0.], [.5, -.23, 0.]], 5, 24, 24)
        self.assertGreater(hull["offset_m"][1][0], 0.)
        with self.assertRaises(ValueError):
            study([[.5, -.25, -10.]], 3, 8, 8)
