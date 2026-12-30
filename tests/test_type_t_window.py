import unittest

from scipy.integrate import quad

from os_physics import solve
from os_physics.type_t import emf


class VoltageAverage(unittest.TestCase):
    def setUp(self):
        self.data = dict(kind="type_t_window", times_s=[0, 1], hot_C=[-45., 85.],
                         reference_C=[25., -24.], weights=[1., 3.], compensation_C=0.)

    def test_cross_zero_twice(self):
        def signal(t):
            return (1+2*t)*(emf(-45+130*t)-emf(25-49*t))
        expected = quad(signal, 0., 1., points=[45/130, 25/49])[0]/2
        row = solve(self.data)
        self.assertAlmostEqual(row["mean_wire_uV"], expected, places=9)
        self.assertAlmostEqual(emf(row["indicated_C"]), expected, places=9)
        self.assertAlmostEqual(row["hot_mean_C"], -45+130*7/12)

    def test_normalization_and_padding(self):
        row = solve(dict(self.data, hot_C=[20., 40., 60.], reference_C=[24., 25., 26.],
                         times_s=[0, 2, 4], weights=[0., 1., 0.], compensation_C=25.))
        self.assertAlmostEqual(row["nonlinear_change_K"], .067941549, places=8)
        extra = solve(dict(self.data, hot_C=[200., 20., 40., 60.], reference_C=[0., 24., 25., 26.],
                           times_s=[-1, 0, 2, 4], weights=[0., 0., 15., 0.], compensation_C=25.))
        self.assertEqual(row, extra)

    def test_constant(self):
        for t in (-200., 25., 400.):
            row = solve(dict(self.data, hot_C=[t, t], reference_C=[25., 25.], compensation_C=25.))
            self.assertAlmostEqual(row["indicated_C"], t)
            self.assertAlmostEqual(row["nonlinear_change_K"], 0.)

    def test_invalid(self):
        for d in (dict(times_s=[0, 0]), dict(weights=[0, 0]), dict(weights=[1, -1]),
                  dict(hot_C=[20]), dict(reference_C=[0, 401]), dict(reference_C=[0, True])):
            with self.assertRaises(ValueError):
                solve(dict(self.data, **d))
