import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.shoe_axial import integrate as volume
from benchmarks.shoe_axial_flux import integrate, kernels
from benchmarks.shoe_free_bath import rise_bounds


class IntegralContact(unittest.TestCase):
    def test_moments(self):
        for t in (1., 6., 30.):
            for i, moment in enumerate(kernels(np.array([0., t]), 2)):
                def f(x):
                    return (2*x**(2*i)*(1+2*np.exp(-40/x**2)+2*np.exp(-160/x**2))
                            /np.sqrt(np.pi*1e7))
                self.assertEqual(moment[0], 0.)
                self.assertAlmostEqual(moment[1], quad(f, 0., np.sqrt(t))[0], delta=1e-13)

    def test_linear_continuation(self):
        row = integrate(64, pressure_heat=False, reversible=False)
        self.assertAlmostEqual(row["mean_K"]-300, rise_bounds(6., 12)[0], places=10)
        self.assertLess(row["max_flux_difference_W_m2"], 1e-6)

    def test_separate_discretizations(self):
        fine = integrate(512)["force_N"]
        self.assertLess(abs(integrate(128)["force_N"]-fine),
                        .27*abs(integrate(64)["force_N"]-fine))
        self.assertLess(abs(volume(64)["rows"][-1]["force_N"]-fine), .04)
        self.assertLess(abs(integrate(512, images=1)["force_N"]-fine), 1e-8)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            integrate(1, end=3.)
        with self.assertRaises(ValueError):
            integrate(8, images=-1)
