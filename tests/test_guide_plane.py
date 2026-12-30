import unittest

import numpy as np

from benchmarks.guide_plane import E, L, W, end_matrix, response, study


class Plane(unittest.TestCase):
    def test_uniform(self):
        h = end_matrix(2)
        np.testing.assert_allclose(h, h.T, atol=1.e-6)
        self.assertAlmostEqual(h.sum()/float(E*W**2/L), 1)
        # Foundation and coupon have the same axial stiffness.
        for sign in (-1, 1):
            r = response(h, 3*sign, 0, 3)
            self.assertTrue(r["stable"])
            np.testing.assert_allclose(r["force_N"][::sign], [.5, 0], atol=1.e-13)

    def test_reverse(self):
        tangent, ramp, plus, minus = study(2, [8])["cases"]
        self.assertLess(max(tangent["force_N"]), 1.e-13)
        self.assertEqual(ramp["force_N"][1], 0)
        self.assertTrue(.06 < ramp["force_N"][0] < .07)
        self.assertLess(plus["residual_N"], 1.e-12)
        self.assertTrue(.85 < plus["force_N"][0] < .87)
        np.testing.assert_allclose(plus["force_N"], minus["force_N"][::-1], atol=1.e-13, rtol=0)
        self.assertAlmostEqual(*plus["force_N"], places=12)
