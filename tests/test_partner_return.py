import unittest

import numpy as np

from benchmarks.shoe_partner_depth import body, slab_grid
from benchmarks.shoe_partner_face import study as faces
from benchmarks.shoe_partner_return import basis, forward, project
from benchmarks.shoe_partner_square import motion
from benchmarks.shoe_partner_temperature import layout


class Return(unittest.TestCase):
    def test_affine_projection(self):
        rows = motion(.002, "reset")
        old_x, old_y, c, _, _ = layout(rows)
        for shoe, coarse in ((True, c[:8]), (False, c[8:])):
            grid = slab_grid(3, shoe, 2)
            x = np.array(grid["nodes_m"])
            yz = x[np.unique(grid["faces"]["x+" if shoe else "x-"]), 1:]
            M = body(yz, 3, shoe, True, plane=2)[0]
            P = basis(x, shoe)
            data = np.column_stack((np.ones(len(x)), x if shoe else x[:, 1:]))
            expected = np.column_stack((np.ones(len(coarse)), old_x if shoe else old_y))
            np.testing.assert_allclose(P @ expected, data, atol=1e-16)
            field, delta = project(M, P, data.T, coarse, True)
            np.testing.assert_allclose(field, expected.T, atol=1e-14)
            np.testing.assert_allclose(delta, 0., atol=1e-14)
            smooth, _ = project(M, P, data.T, coarse, False)
            np.testing.assert_allclose(smooth @ coarse, data.T @ M.sum(axis=0), atol=1e-14)
            np.testing.assert_allclose(smooth[0], 1.)

    def test_forward_and_reverse(self):
        rows = motion(.002, "reset")
        for flag in (False, True):
            capture = {}
            r = faces({"A": rows}, plane=2, plate_plane=1, depth=(2, 1), bins=1,
                      consistent=flag, thermal_capture=capture)
            bank = capture["A"]
            bank.pop("history")
            T, metric, value, residual = forward(**bank)
            result = r["cases"]["A"]
            self.assertAlmostEqual(result["refined_J"], value, delta=1e-15)
            self.assertAlmostEqual(result["work_J"], T[-1] @ metric.sum(axis=0), delta=1e-15)
            self.assertLess(residual, 1e-15)

    def test_transfer_weights_at_fixed_temperature(self):
        from benchmarks.shoe_partner_return import metric_for

        grid = slab_grid(3, True, 2)
        x = np.array(grid["nodes_m"])
        P = basis(x, True)
        C = layout(motion(.002, "reset"))[2][:8]
        yz = x[np.unique(grid["faces"]["x+"]), 1:]
        M = body(yz, 3, True, True, plane=2)[0]
        D = metric_for(grid, 3, 2, True, "lumped", M)
        np.testing.assert_allclose(M, metric_for(grid, 3, 2, True, "consistent", D))
        np.testing.assert_allclose(D.sum(axis=0), M.sum(axis=0))
        self.assertEqual(np.count_nonzero(D), len(x))
        T = np.eye(len(x))
        for W in (D, M):
            smooth, correction = project(W, P, T, C, False)
            fit, delta = project(W, P, T, C, True)
            np.testing.assert_allclose(C @ smooth.T, M.sum(axis=0), atol=1e-15)
            np.testing.assert_allclose(C @ fit.T, M.sum(axis=0), atol=1e-15)
            self.assertGreaterEqual((smooth-correction[:, None]/C.sum()).min(), -1e-14)
            self.assertLess((fit-delta[:, None]/C.sum()).min(), -.01)
        self.assertGreater(abs(project(M, P, T, C, True)[0]-project(D, P, T, C, True)[0]).max(), .01)
