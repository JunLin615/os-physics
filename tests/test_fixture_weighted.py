import unittest

import numpy as np
from scipy.sparse import eye

from benchmarks.fixture_feedback import study
from benchmarks.fixture_weighted import average, diagnostics


class Weighted(unittest.TestCase):
    def test_quarter_points_sign_and_exact_variance(self):
        points = np.array([[.0185, 0., 0.], [.0195, 0., 0.]])
        H, f = eye(2, format="csr"), np.ones(2)
        Q, d, p, B = average(points, f, H, 1)
        np.testing.assert_allclose(d, [1., 1., 0., 0., 0., 0.])
        np.testing.assert_allclose(p, d/2e-6)
        t = np.array([1., -1.])
        np.testing.assert_allclose(B @ t, [.5, -.5, 0., 0., 0., 0.])
        result = diagnostics(Q, d, p, B, f, H, t, points)
        self.assertAlmostEqual(result["dissipation_WK"], .2)
        self.assertAlmostEqual(result["lost_WK"], .6)
        self.assertAlmostEqual(result["local_l1_W"], .6)
        for key in ("closure_WK", "return_l1_W", "power_error_W"):
            self.assertAlmostEqual(result[key], 0.)
        # A signed excess may locally reverse even though both mappings are positive.
        signed = diagnostics(Q, d, p, B, f, H, np.array([2., -1.]), points)
        self.assertAlmostEqual(signed["reversed_abs_W"], .05)

    def test_affine_excess_uniform_pressure(self):
        from benchmarks.fixture_transfer import basis
        for n in (2, 4, 8):
            # Two-point Gauss on each rectangle. Unit total force.
            x, _ = np.polynomial.legendre.leggauss(2)
            u, v = (a.ravel() for a in np.meshgrid(*[
                ((np.arange(m)[:, None]+(x+1)/2)/m).ravel() for m in (n, 2*n)]))
            points = np.column_stack((.018+.002*u, .008*v, np.zeros_like(u)))
            f = np.full(len(u), 1./len(u))
            H = basis(points, (10, 2, 1), "P1")
            excess = np.tile(np.arange(11)-9.5, 6)
            Q, d, p, B = average(points, f, H, n)
            np.testing.assert_allclose(p, 1./(.002*.008))
            row = diagnostics(Q, d, p, B, f, H, excess, points)
            h = 1./n
            self.assertAlmostEqual(row["local_l1_W"], .4*h*h/3, places=13)
            self.assertAlmostEqual(row["lost_WK"], .4*h*h*(1/6-h/9), places=13)

    def test_open_and_bad_force(self):
        H = eye(0, format="csr")
        Q, d, p, B = average(np.empty((0, 3)), np.empty(0), H, 2)
        self.assertEqual(B.nnz, 0)
        self.assertEqual(d.sum(), 0.)
        with self.assertRaises(ValueError):
            average(np.array([[.019, 0., 0.]]), np.array([-1.]), eye(1), 1)
        with self.assertRaises(ValueError):
            study(weighted=True)

    def test_coupled(self):
        run = study("P1", trilinear=True, heater_W=1.e-5, mechanical_cooling=True,
                    adjoint=True, trace_plane=2, weighted=True)
        self.assertNotIn("unresolved", run)
        self.assertLess(abs(run["history"][-1]["balance_W"]), 1.e-9)
        row = run["weighted"]
        self.assertGreater(row["local_l1_W"], 0.)
        self.assertGreater(row["lost_WK"], 0.)
        for key in ("power_error_W", "return_l1_W", "closure_WK", "min_weight"):
            self.assertLess(abs(row[key]), 1.e-14)
