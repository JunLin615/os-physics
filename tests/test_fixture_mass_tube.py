import unittest

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.fixture_mass_tube import advance, check, controls, peak, propagate


class MovingContact(unittest.TestCase):
    def test_interior_maximum(self):
        nodes = np.polynomial.legendre.leggauss(9)[0]
        x = np.tile(np.linspace(0., 1., 5), (3, 1))
        data = (1.-(x.ravel()[:, None]-.13)**2)*(1.-(nodes-.19)**2)
        self.assertLess(data.max(), 1.)
        self.assertGreater(peak(nodes, controls(x.shape) @ data), 1.)

    def test_passive_limit(self):
        self.assertEqual(advance(1., 2., (0., 3., 4., 5., 6.), 4., 0., 2.), (39., 14.))
        with self.assertRaises(ValueError):
            check(levels=0)

    def test_scalar_switch(self):
        # Unit acceleration, stop at .1 m. Compare the zero reconstructed
        # difference and the free baseline against two moving-stop paths.
        def solve(alpha):
            def rhs(t, y):
                u, v, a = y
                return v, 1.-max(0., u-.1)-alpha*v, u
            sol = solve_ivp(rhs, (0., 1.), np.zeros(3), method="Radau",
                            rtol=1.e-11, atol=1.e-13)
            self.assertTrue(sol.success)
            return sol.y[:, -1]

        dt, alpha = .01, .3
        base, delta = [], []
        for i in range(100):
            end = (i+1)*dt
            base.append((i*dt, dt, .5*end**2, 0., 0.))
            delta.append((i*dt, dt, 0., 0., alpha*end*dt))
        paths = (base, delta)
        test = propagate(paths, 1., [(.1, 0.), (1., 1.)], alpha, (0., 1.))
        a, b = solve(0.), solve(alpha)
        self.assertLess(abs(a[1]-1.), test["baseline_speed_error_sqrtkg_m_s"])
        self.assertLess(abs(b[1]-a[1]), test["change_speed_error_sqrtkg_m_s"])
        self.assertLess(abs(b[2]-a[2]), test["mean_error_sqrtkg_m"])
        self.assertLess(max(a[0], b[0]), test["required_m"])
        self.assertIn("unresolved", propagate(paths, 1., [(.1, 0.)], alpha, (0., 1.)))

    def test_grouped_comparison(self):
        from benchmarks.fixture_mass_front import active, pieces

        grid = np.tile(np.linspace(-1., 1., 5), (3, 1))**2-.2
        grid[0] += .25
        basis = controls(grid.shape, local=True)
        blocks = (basis @ grid.ravel()).reshape(-1, 3, 3)
        areas = pieces(blocks, 3)
        self.assertEqual(len(areas), 64)
        np.testing.assert_allclose(areas.sum(axis=0), active(grid, 5))
        self.assertGreater(areas[:, 1].max(), 0.)
        self.assertEqual(areas[:, 1].min(), 0.)

        # Same rate² = sum(g² S) and drive = sum(g S U) as a scalar comparison.
        step = (0., .4, np.array([2., 1.]), .1, .2)
        grouped = advance(.2, .3, step, np.array([1., 2.]), np.array([2., .5]))
        scalar = advance(.2, .3, (0., .4, 2.5, .1, .2), 2., 1.)
        np.testing.assert_allclose(grouped, scalar)
        with self.assertRaises(ValueError):
            check(local=True, depth=1)

    def test_cut_assembly_comparison(self):
        # Exact comparison P''=4(P+.2)+.3 from rest, no switchable band.
        h = .5
        step = (0., h, 0., 0., 0., .2)
        p, e = advance(0., 0., step, 1., 0., drive=.3, tangent=4.)
        self.assertAlmostEqual(p, 1.1*(np.cosh(1.)-1.)/4)
        self.assertAlmostEqual(e, 1.1*np.sinh(1.)/2)
        # A common constant residual only forces the baseline directly.
        pair = ([step], [(0., h, 0., 0., 0., 0.)])
        out = propagate(pair, 1., [(1., 0.)], 0., (0., h), force=.3, tangent=4.)
        self.assertEqual(out["change_speed_error_sqrtkg_m_s"], 0.)
        self.assertAlmostEqual(out["baseline_speed_error_sqrtkg_m_s"], e)
        with self.assertRaises(ValueError):
            check(cut_depth=-1)

    def test_minimum_mass_extension(self):
        from benchmarks.fixture_mass_tube import coefficients

        nodes = np.polynomial.legendre.leggauss(9)[0]
        m = np.diag([1., 2., 3.])
        trace = np.array([[1., 0., 2.], [0., 1., 1.]])
        gram = trace @ np.linalg.solve(m, trace.T)
        root = np.linalg.cholesky(gram)
        field = np.array([1.+nodes, 1.-nodes**2])
        peak = np.linalg.norm(np.linalg.solve(root, coefficients(nodes, field)), axis=0).max()
        extension = np.linalg.solve(m, trace.T) @ np.linalg.solve(gram, field)
        np.testing.assert_allclose(trace @ extension, field)
        self.assertLess(np.sqrt((extension*(m @ extension)).sum(axis=0)).max(), peak)

    def test_signed_intervals(self):
        from benchmarks.fixture_mass_tube import signed_intervals

        def record(value, radius, **other):
            return dict(mean_nrad=value, moving_radius_nrad=radius, **other)
        data = dict(point=record(.2, 20., adjoint=dict(radius_nrad=.1)),
                    area=record(3., 1., adjoint=dict(unresolved="test")),
                    pitch=record(1.5, .5))
        result = signed_intervals(data)
        self.assertEqual(result["point"]["sign"], 1)
        self.assertEqual(result["point_residual"]["sign"], -1)
        np.testing.assert_allclose(result["point_residual"]["interval_nrad"], [-1.9, -.7])
        self.assertIsNone(result["area_residual"]["sign"])
        self.assertEqual(data["point"]["moving_radius_nrad"], 20.)
        with self.assertRaises(ValueError):
            check(layers=0)
