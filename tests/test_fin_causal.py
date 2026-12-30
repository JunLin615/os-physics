import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.fin_causal import C, M, RHO, history, image_tail, integrals, screen


class CausalTransfer(unittest.TestCase):
    def test_irregular_integral(self):
        t = np.array([0., .2, .41, 2., 4., 5., 10., 20.])
        near = np.sin(t)+.2
        k, d = 15., .0078
        alpha = k/(RHO*C)
        y, mass, start = history(t, near, d, k)
        def kernel(age):
            return d/np.sqrt(4*np.pi*alpha*age**3)*np.exp(-d**2/(4*alpha*age)-alpha*M**2*age)
        for i in range(1, len(t)):
            end = t[i]
            def f(age):
                return kernel(age)*(np.interp(end-age, t, near)-.2*np.exp(-alpha*M**2*(end-age)))
            ref = quad(f, 0., end, points=end-t[1:i], epsabs=1e-13, epsrel=1e-12)[0]
            self.assertAlmostEqual(ref+.2*np.exp(-alpha*M**2*end), y[i]+.2*start[i], places=12)
        self.assertEqual(y[0], 0.)
        self.assertTrue(np.all(np.diff(mass) >= 0.))

    def test_tip_and_dc(self):
        d, length = .008, .02
        mass, first = integrals(1e6, d, .00001)
        self.assertAlmostEqual(mass, np.exp(-d*M))
        self.assertAlmostEqual(first, mass*d/(2*.00001*M))
        exact = np.cosh(M*(length-d))/np.cosh(M*length)
        self.assertLess(abs(exact-mass), image_tail(d, length))

    def test_two_constant_runs(self):
        t = np.array([0., .2, .41, 3., 11.])
        run = (t, np.full_like(t, .1), np.full_like(t, -.2))
        self.assertAlmostEqual(screen([run, run])["sample_floor_K"], 0.)
        with self.assertRaises(ValueError):
            history(t+.001, t, .007, 15.)

    def test_continuous_spacing_cell_contains_interior_case(self):
        from benchmarks.fin_causal import cover
        t = np.array([0., .2, .41, 1., 2., 9., 30., 80.])
        a = 10*(1-np.exp(-t/10))
        b = .2+history(t, a, .00773, 15.)[0]
        runs = [(t, a, b), (t, a, b)]
        self.assertLess(cover(runs, 7.6, 7.9, 2)["min_floor_K"], 1e-9)
        perturbed = [(t, a, b), (t, a, b+np.sin(t))]
        whole = cover(perturbed, 7.6, 7.9, 1)["min_floor_K"]
        self.assertGreater(whole, .05)
        for d in [7.6, 7.61, 7.73, 7.89, 7.9]:
            self.assertLessEqual(whole, screen(perturbed, d)["sample_floor_K"]+1e-10)
