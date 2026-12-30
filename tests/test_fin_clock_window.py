from fractions import Fraction as Q
from types import SimpleNamespace
import unittest

import mpmath
import numpy as np

from benchmarks.fin_clock_residual import integrate
from benchmarks.fin_clock_window import Primitive, probe


class ClockWindow(unittest.TestCase):
    def test_piecewise_polynomial(self):
        piece = SimpleNamespace(coef=np.array([[1., 2.], [1., -1.]]))
        trial = Primitive([0., .5], [piece])
        self.assertEqual(trial(.25), ([2, 0], [Q(3, 8), 0]))
        self.assertEqual(trial(.375), ([Q(3, 2), 0], [Q(19, 32), 0]))
        self.assertEqual(trial(.5), ([1, 0], [Q(3, 4), 0]))
        with self.assertRaises(ValueError):
            trial(.51)

    def test_stored_area_corruption(self):
        edges = [0., .25, .5]
        pieces, _ = integrate(0j, edges, [1.], [1.], [1., 0j])
        pieces[1].area[0, 0] += 1/64
        row, = probe(0., edges, [1.], [1.], pieces, [[.125, .375]])
        # At a ramp boundary the production filter selects the left
        # piece, even if the next piece has an incorrect integration base.
        edge, = probe(0., edges, [1.], [1.], pieces, [[.125, .25]])
        self.assertLess(edge["mean_defect"], 1e-12)
        self.assertAlmostEqual(row["mean_defect"], 1/16)
        self.assertLess(row["endpoint_bound"], 1e-12)

    def test_exact_complex_exposure(self):
        mp = mpmath.mp.clone()
        mp.dps = 65
        f, tau = .25, .5
        edges = [0., .5, 1.]
        pieces, _ = integrate(2j*np.pi*f, edges, [1.], [tau], [1/(1+2j*np.pi*f*tau), 0j])
        a, b = .125, .75
        row, = probe(f, edges, [1.], [tau], pieces, [[a, b]])
        x, y = (p(np.array([t]))[1, 0] for p, t in zip(pieces, (a, b)))
        s = 2j*mp.pi*f
        exact = (mp.exp(s*b)-mp.exp(s*a))/(s*(1+s*tau)*(b-a))
        self.assertLessEqual(abs(exact-(y-x)/(b-a)), row["mean_bound"])
        self.assertLess(row["mean_bound"], 1e-12)
