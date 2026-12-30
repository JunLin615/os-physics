import unittest

from mpmath.ctx_iv import MPIntervalContext

from benchmarks.feedback_pair_local import local, system
from benchmarks.feedback_pair_turn import balance


class LocalTurn(unittest.TestCase):
    def test_derivatives(self):
        iv = MPIntervalContext()
        iv.dps = 32
        t, f = 315., .38
        h, d = .001, .0001
        values, jac = system(iv, iv.mpf(t), iv.mpf(f))
        def slope(x):
            return (balance(t+h, x)-balance(t-h, x))/(2*h)
        self.assertAlmostEqual(float(values[0].mid), balance(t, f), places=10)
        self.assertAlmostEqual(float(values[1].mid), slope(f), places=5)
        self.assertAlmostEqual(float(jac[0][1].mid),
                               (balance(t, f+d)-balance(t, f-d))/(2*d), places=4)
        self.assertAlmostEqual(float(jac[1][0].mid),
                               (balance(t+h, f)-2*balance(t, f)+balance(t-h, f))/h**2, places=4)
        self.assertAlmostEqual(float(jac[1][1].mid), (slope(f+d)-slope(f-d))/(2*d), places=4)

    def test_success_and_failure(self):
        row = local(dict(t_K=[310.107167, 310.107176], share=[.26672583, .26672590]))
        self.assertTrue(row["contracted"] and row["simple"])
        self.assertLess(row["norm_upper"], 1.)
        self.assertLess(row["image"][1][0], .2667258911)
        self.assertGreater(row["image"][1][1], .2667258911)
        broad = local(dict(t_K=[300., 360.], share=[0., 1.]))
        self.assertFalse(broad["contracted"])
        self.assertIn("unresolved", broad)
