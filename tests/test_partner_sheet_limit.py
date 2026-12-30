import unittest

import numpy as np

from benchmarks.shoe_partner_sheet_limit import H, P, SCALE, W, estimate
from benchmarks.shoe_strip_compliance import Platen


class SheetLimit(unittest.TestCase):
    def test_forces_and_identity(self):
        yz = np.array([[0., 0.], [.01, 0.], [0., .01], [.01, .01]])
        p = Platen(yz, [[0, 1, 3], [0, 3, 2]], [1, 1], 7e9, sheet_n=1, alpha_per_K=1e-5)
        for i, m in enumerate(np.eye(6)):
            f = p.sheet.cell_loads(m, p.u).reshape(-1, 3)[p.nodes]
            reduced = np.r_[f[:, 0], f[1, 1], f[2, 2], f[3, 2], f[3, 1]]
            np.testing.assert_allclose(reduced, SCALE*H[:, i], atol=1e-15)
            np.testing.assert_allclose(f[:, 1:].sum(axis=0), 0., atol=1e-15)
            np.testing.assert_allclose(f[0, 1:], -reduced[4:6], atol=1e-15)
            np.testing.assert_allclose([f[1, 2], f[2, 1]], -reduced[6:], atol=1e-15)
        for t in np.eye(4):
            np.testing.assert_allclose(p.sheet.loads(t, p.u), p.sheet.cell_loads(P @ t, p.u), atol=1e-15)
        np.testing.assert_array_equal(W @ H @ P, 0.)
        np.testing.assert_array_equal((H @ P)[0]+2.5*P.sum(axis=0), [-5, 0, 0, 0])

    def test_lateral_contrast_and_sign(self):
        for m in ([1., 0., 0., 0., 0., 0.], [1., 1., 1., 0., 0., 1.], P @ [1., 2., 3., 4.]):
            for flag in (False, True):
                s = estimate(m, flag)
                self.assertEqual(s["status"], 0)
                self.assertLess(abs(s["heat_error_J"]), 1e-14)
                self.assertGreaterEqual(s["load_error_N"]+1e-14, s["lower_N"])
        self.assertGreater(estimate([1., 0., 0., 0., 0., 0.], False)["lower_N"], .1)
        self.assertAlmostEqual(estimate(P @ [1., 2., 3., 4.], True)["load_error_N"], 0.)
        self.assertEqual(estimate([-1.]*6, True)["status"], 2)
