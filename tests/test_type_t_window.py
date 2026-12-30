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

    def test_shared_bias_with_crossings(self):
        case = dict(self.data, hot_error_K=[1., 2.], reference_error_K=.5, common_error_K=3.)
        result = solve(case)
        for end, sign in zip(result["indicated_range_C"], (-1, 1)):
            def sample(u):
                h = -45+130*u+sign*(1+u)
                c = 25-49*u-sign*.5
                return (1+2*u)*max(sign*(emf(h+d)-emf(c+d)) for d in [-3., 3.])
            direct = quad(sample, 0., 1., points=[(70-1.5*sign)/(179+sign)],
                          epsabs=1e-9, epsrel=1e-12)[0]/2
            self.assertAlmostEqual(sign*emf(end), direct, delta=1e-7)
        self.assertEqual(result["indicated_C"], solve(self.data)["indicated_C"])

    def test_common_mode_cancellation(self):
        result = solve(dict(self.data, hot_C=self.data["reference_C"], common_error_K=20.))
        self.assertEqual(result["indicated_range_C"], [0., 0.])
        for d in (dict(common_error_K=-1.), dict(hot_error_K=[0.]),
                  dict(reference_error_K=500.), dict(hot_error_K=True)):
            with self.assertRaises(ValueError):
                solve(dict(self.data, **d))
