import unittest

import mpmath
import numpy as np

from benchmarks.fin_clock_filter import audit
from benchmarks.fin_clock_residual import integrate


class ClockFilter(unittest.TestCase):
    def test_periodic_scalar_and_jump(self):
        mp = mpmath.mp.clone()
        mp.dps = 65
        f = .02
        s = 2j*np.pi*f
        edges = [500.1, 500.125, 500.3, 500.5]
        g, u = [1., 1.], [.3, .3]
        start = np.exp(s*edges[0])/(1+s*.3)
        pieces, _ = integrate(s, edges, g, u, [start, 0j])
        for step in (0, 1):
            if step:
                pieces[1].coef[0, 0] += .002j
            result = audit(f, edges, g, u, pieces)
            if step:
                self.assertGreater(result["jumps"], .0039)
            else:
                self.assertLess(result["state"], 1e-12)
            for k, piece in enumerate(pieces):
                n = piece.coef.shape[1]
                for j, coefficients in enumerate(piece.coef.T):
                    for x in (0, .375, 1):
                        t = edges[k]+(mp.mpf(edges[k+1])-edges[k])*(j+x)/n
                        exact = mp.expj(2*mp.pi*f*t)/(1+2j*mp.pi*f*.3)
                        value = mp.fsum(mp.mpc(complex(v))*mp.mpf(x)**i
                                        for i, v in enumerate(coefficients))
                        self.assertLessEqual(abs(value-exact), result["state"])

    def test_zero_drive_frequency(self):
        edges = [0., .25, .5]
        pieces, _ = integrate(0j, edges, [1.], [1.], [1., 0j])
        result = audit(0., edges, [1.], [1.], pieces)
        self.assertGreaterEqual(result["state"], abs(pieces[1].coef[0, 0]-1))
        for piece in pieces:
            piece.coef[0, :] = 1.
            piece.coef[1:, :] = 0.
        self.assertEqual(audit(0., edges, [1.], [1.], pieces)["state"], 0.)
        pieces[0].coef[1, 0] = .001
        self.assertGreater(audit(0., edges, [1.], [1.], pieces)["residual"], .004)
        with self.assertRaises(ValueError):
            audit(0., edges, [1.], [0.], pieces)
