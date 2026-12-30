import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_dynamic import exposure
from benchmarks.fixture_initial_dual import pulls, tail


class InitialDual(unittest.TestCase):
    def test_transpose_clipped_gate(self):
        mass = np.array([[4., 1.], [1., 2.]])
        stiffness = np.diag([2., 10.])
        damping = np.array([[3., -.25], [-.25, 1.]])
        probe = np.array([-2., 3.])
        gate = (.17, .81)
        g = pulls(*map(csr_matrix, (mass, stiffness, damping)), probe, .25, 4, gate)
        for name, grad in g.items():
            start = np.array([1., -3.])
            u, v = start.copy(), np.zeros(2)
            a = np.linalg.solve(mass, -stiffness @ u) if name == "consistent" else np.zeros(2)
            rows = []
            for i in range(5):
                rows.append(dict(time_s=i*.25, tilt_nrad=probe @ u, tilt_rate_nrad_s=probe @ v))
                # Independent displacement/velocity block equations.
                block = np.block([[np.eye(2), -.125*np.eye(2)],
                                  [.125*stiffness, mass+.125*damping]])
                rhs = np.r_[u+.125*v, mass @ (v+.125*a)]
                u, v = np.linalg.solve(block, rhs).reshape(2, 2)
                a = np.linalg.solve(mass, -stiffness @ u-damping @ v)
            self.assertAlmostEqual(grad @ start, exposure(rows, *gate)["mean_nrad"], places=12)

    def test_dual_extremizer(self):
        mass = csr_matrix(np.diag([4., 2., 1.]))
        vectors = np.array([[.5], [0.], [0.]])
        grad = np.array([100., 2., 3.])
        row = tail(mass, vectors, np.array([1., -1., -3.]), dict(example=grad))["example"]
        self.assertAlmostEqual(row["omitted_nrad"], -11.)
        self.assertAlmostEqual(row["radius_nrad"], 11.)

    def test_bad_gate_and_refinement(self):
        from benchmarks.fixture_initial_modes import check
        with self.assertRaises(ValueError):
            check(tangent_steps=[4, 4])
        data = csr_matrix(np.eye(2))
        with self.assertRaises(ValueError):
            pulls(data, data, data, np.ones(2), .25, 4, (0., 1.01))

    def test_varying_right_tangent(self):
        m = csr_matrix([[1.]])
        k0 = csr_matrix([[2.]])
        frames = [(csr_matrix([[k]]), csr_matrix([[d]])) for k, d in [(4., .5), (1., .25)]]
        g = pulls(m, k0, m, np.ones(1), 1., 2, (0., 2.), endpoints=frames)
        for name in g:
            u, v, a = 1., 0., -2. if name == "consistent" else 0.
            area = 0.
            for k, d in ((4., .5), (1., .25)):
                # Eliminate u1 = u + (v+v1)/2 from velocity balance.
                end = (v+.5*a-.5*k*(u+.5*v))/(1.+.5*d+.25*k)
                area += u+v/3+end/6
                u += .5*(v+end)
                v, a = end, -k*u-d*end
            self.assertAlmostEqual(g[name][0], area/2, places=12)
        with self.assertRaises(ValueError):
            pulls(m, k0, m, np.ones(1), 1., 2, (0., 2.), endpoints=frames[:1])
