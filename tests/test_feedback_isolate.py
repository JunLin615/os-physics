import unittest

from mpmath.ctx_iv import MPIntervalContext

from benchmarks.feedback_isolate import equation, isolate
from benchmarks.feedback_roots import problem, residual


class Isolation(unittest.TestCase):
    def test_matrix_and_derivative(self):
        iv = MPIntervalContext()
        iv.dps = 35
        _, beam, law = problem()
        for t in (300., 307., 313., 350.):
            value, slope, denom = equation(iv, iv.mpf(t), iv.mpf(1))
            self.assertGreater(denom, 0)
            self.assertAlmostEqual(float((value/denom).mid), residual(t, beam, law), places=11)
            h = 1e-5
            a, b = [float(equation(iv, iv.mpf(t+s), iv.mpf(1))[0].mid) for s in (-h, h)]
            self.assertLess(abs((b-a)/(2*h)-float(slope.mid)), 1e-7*max(1., abs(float(slope.mid))))

    def test_scan_and_budget(self):
        self.assertTrue(isolate(depth=2)["unresolved"])
        report = isolate(depth=16)
        self.assertFalse(report["unresolved"])
        self.assertEqual([r["rising"] for r in report["roots"]], [False, True, False])
        for row, expected in zip(report["roots"], [307.11914479, 310.85889504, 313.70818312]):
            a, b = row["bracket_K"]
            self.assertLess(a, expected)
            self.assertLess(expected, b)
        with self.assertRaises(ValueError):
            isolate("2")
