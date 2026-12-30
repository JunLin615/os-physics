from importlib.util import find_spec
import unittest

import numpy as np

from benchmarks.base_matrix import _line, real, residuals, study, taylor, tensor


class MatrixAudit(unittest.TestCase):
    def test_gradient_and_mass(self):
        m, k, b = _line(3, real(1)/3)
        x = np.linspace(0., 1., 7)
        self.assertAlmostEqual(x**2 @ m @ x**2, 1/5)
        self.assertAlmostEqual(x**2 @ k @ x**2, 4/3)
        self.assertAlmostEqual(x**2 @ b @ x, 2/3)
        self.assertAlmostEqual(x @ b @ x**2, 1/3)
        with self.assertRaises(ValueError):
            tensor(3)

    def test_residual_scale(self):
        m = np.eye(2)
        k = np.diag([2., 8.])
        report = residuals(m, k, np.array([2., 4.]), np.eye(2))
        self.assertEqual(report["worst_index"], 1)
        self.assertAlmostEqual(report["max_relative"], 1/3)
        self.assertEqual(report["mass_gram_max"], 0.)

    def test_ramp(self):
        samples = np.array([.23, 0., .1, .1])
        tau = .03
        values = taylor(np.zeros((1, 1)), np.ones((1, 1)), np.ones(1),
                        [0., .1, .3], [[0.], [-.1], [-.3]], 0., tau, samples, .01, 20)
        t = samples
        expected = t**3/6-tau*t**2/2+tau**2*t+tau**3*np.expm1(-t/tau)
        np.testing.assert_allclose(values, expected, rtol=1e-13, atol=1e-18)

    @unittest.skipUnless(find_spec("skfem") and np.finfo(real).nmant > 52,
                         "requires scikit-fem and extended precision")
    def test_physical_clocks(self):
        result = study(1)
        self.assertLess(max(result["relative_max_entry"].values()), 1e-13)
        self.assertLess(result["mass_inverse_error"], 1e-16)
        for key in ("assembled", "tensor"):
            self.assertLess(result[key]["max_relative"], 1e-10)
            self.assertLess(result[key]["mass_gram_max"], 1e-12)
        for key in ("minimum", "maximum"):
            row = result[key]
            self.assertLess(abs(row["taylor_change_rad"]), 1e-19)
            self.assertLess(abs(row["modal_minus_taylor_rad"]), 1e-15)
            self.assertLess(abs(row["dop853_minus_taylor_rad"]), 1e-15)
