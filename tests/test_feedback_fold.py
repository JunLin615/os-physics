import unittest

from mpmath.ctx_iv import MPIntervalContext

from benchmarks.feedback_fold import check, derivative, folds


class TurningPoint(unittest.TestCase):
    def test_derivative(self):
        iv = MPIntervalContext()
        iv.dps = 35
        for t in (303., 312., 331.):
            h = iv.mpf("1e-9")
            values = [derivative(iv, iv.mpf(t)+s*h)[0] for s in (-1, 1)]
            finite = (values[1]-values[0])/(2*h)
            slope = derivative(iv, iv.mpf(t))[1]
            self.assertLess(abs(float((slope/finite-1).mid)), 1e-12)

    def test_close_pair(self):
        report = folds(18)
        self.assertFalse(report["unresolved"])
        row, = report["folds"]
        self.assertEqual(row["kind"], "min")
        a, b = row["bracket_K"]
        low, high = check(.870107, 312.44555, .01)
        self.assertLess(low, a)
        self.assertLess(b, high)
        self.assertLess(high-low, .0024)
        self.assertTrue(folds(4)["unresolved"])
