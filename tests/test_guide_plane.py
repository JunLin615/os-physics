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

    def test_two_roots(self):
        from benchmarks.guide_edge_roots import contact
        # r²-1/4 on [-1,1]. The central half loads the opposite face.
        u = np.array([.75, -.25, .75])
        push, tangent, faces, fractions = contact(u, 0, 1)
        np.testing.assert_allclose(fractions, [.5, .5])
        np.testing.assert_allclose(faces, [1/6, 1/12])
        np.testing.assert_allclose(tangent @ u, push, atol=1e-16)
        self.assertAlmostEqual(push.sum(), 1/12)

    def test_tangent_and_constant(self):
        from benchmarks.guide_edge_roots import contact
        for sign in (-1, 1):
            u = sign*np.array([2., 1., 2.])
            _, _, faces, fractions = contact(u, 1, 3)
            np.testing.assert_allclose(faces[::sign], [1, 0])
            np.testing.assert_allclose(fractions[::sign], [1, 0])
            push, tangent, _, _ = contact(sign*np.ones(5), 1, 3)
            self.assertFalse(push.any() or tangent.any())

    def test_split_balance(self):
        _, _, plus, minus = study(2, [3], split=True)["cases"]
        rows = plus["split"]["history"]
        self.assertGreater(rows[0]["residual_N"], 1e-4)
        self.assertTrue(plus["split"]["within_target"])
        np.testing.assert_allclose(rows[-1]["force_N"],
                                   minus["split"]["history"][-1]["force_N"][::-1],
                                   atol=1e-13, rtol=0)
