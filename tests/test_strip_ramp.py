import unittest

import numpy as np

from benchmarks.shoe_strip_ramp import _pieces, _point, compare


class StripRamp(unittest.TestCase):
    def test_partition(self):
        fields = np.array([[1., -2., 3.], [-1., 2., -3.], [1., 0., -2.], [0., 0., 0.]])
        parts = _pieces(fields)
        self.assertAlmostEqual(sum(abs(np.linalg.det(t)) for t in parts), 1.)
        for t in parts:
            for field in fields:
                p = t @ field
                self.assertFalse(p.min() < -1e-14 and p.max() > 1e-14)

    def test_exact_collinear(self):
        p = np.array([2., 1., -1., -2., 2.])
        trial = np.column_stack(([2., 2., 2., 30., 36.], np.zeros(5)))
        ledger, shear, endpoint = _point(p, trial, 1., 1.)
        np.testing.assert_allclose(ledger.sum(axis=0), [.5, 1., 1.5])
        np.testing.assert_allclose(shear, [2., 0.])
        np.testing.assert_allclose(shear, endpoint)

    def test_replay(self):
        r = compare(4, divisions=1)
        self.assertAlmostEqual(r["area_m2"], 1e-4)
        self.assertTrue(r["pair_exceeded"])
        self.assertGreater(r["continuing_J"], 0.)
        np.testing.assert_allclose(np.add(r["rule_change_N"], r["quadrature_change_N"]),
                                   r["change_N"], atol=1e-16)
