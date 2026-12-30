import unittest

import numpy as np
from scipy.sparse import eye

from benchmarks.fixture_reversal import limit, ramp
from benchmarks.fixture_weighted import average


class Reversal(unittest.TestCase):
    def test_analytic_reversal_and_missed_sign_change(self):
        for crossing in (.12, .88):
            coarse = ramp(8, crossing, 4)
            fine = ramp(8, crossing, 16)
            self.assertAlmostEqual(coarse["exact_reversed_W"], 1.e-5/12)
            self.assertEqual(coarse["averaged"]["reversed_abs_W"], 0.)
            self.assertGreater(fine["averaged"]["reversed_abs_W"], 8.e-7)
            self.assertLess(fine["limited"]["reversed_abs_W"], 1.e-16)
            self.assertGreater(fine["limited_crossing_max_W_per_N"], 2.e-4)
            self.assertLess(fine["support"]["reversed_abs_W"], 1.e-16)
            self.assertLess(fine["return_l1_W"], 1.e-14)
        for n in (1, 2):
            row = ramp(n)
            self.assertAlmostEqual(row["averaged"]["reversed_abs_W"], row["exact_reversed_W"])

    def test_signed_zero_and_frozen_forms(self):
        points = np.array([[.0185, 0., 0.], [.0195, 0., 0.]])
        H, f = eye(2, format="csr"), np.ones(2)
        Q, d, _, B = average(points, f, H, 1)
        for t in (np.array([2., -1.]), np.array([0., 1.]), np.array([-1., -2.])):
            theta, watts, robin = limit(Q, d, B, f, H, t)
            self.assertTrue(np.all((0 <= theta) & (theta <= 1)))
            self.assertTrue(np.all(watts*t >= -1e-15))
            self.assertAlmostEqual(watts.sum(), .4*t.sum())
            np.testing.assert_allclose(robin @ t, watts, atol=1e-15)
            np.testing.assert_allclose(watts[t == 0], 0.)
            eigen = np.linalg.eigvalsh(robin.toarray())
            self.assertGreaterEqual(eigen.min(), -1.e-15)
            self.assertLessEqual(eigen.max(), .4+1.e-15)
