import unittest

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import csr_matrix

from benchmarks.fixture_mass_adjoint import backward


class GateAdjoint(unittest.TestCase):
    def test_affine_forward_identity(self):
        m = np.array([[2., .3], [.3, 1.]])
        bulk = np.array([[3., -.4], [-.4, 2.]])
        k = bulk+np.diag([.2, .6])
        dk = -.3*bulk
        probe = np.array([1., -.6])
        force = np.array([[.5, -.2], [.6, .2]])
        alpha, beta = .43, .17
        duration = 3.
        a, end = .52, 1.76
        initial = np.arange(8)*.15-.3

        def forward(t, y):
            u, v, q, z = y[:8].reshape(4, 2)
            matrix = k+t/duration*dk
            damping = beta*(bulk+t/duration*dk)
            b = np.linalg.solve(m, force[0]-matrix @ u-damping @ v)
            d = np.linalg.solve(m, force[1]-matrix @ q-damping @ z)-alpha*(v+z)
            return np.r_[v, b, z, d, probe @ q]

        ref = solve_ivp(forward, (0., end), np.r_[initial, 0.], t_eval=[a, end],
                        method="Radau", rtol=1.e-11, atol=1.e-13)
        self.assertTrue(ref.success)
        target = np.diff(ref.y[-1])[0]/(end-a)
        pieces = []

        def record(left, right, b):
            pieces.append((right-left)*np.sum(b.mean(axis=-1)*force))

        out = backward(*map(csr_matrix, (m, k, bulk, dk)), probe, duration, (a, end),
                       alpha, beta, 1.e-8, record)
        value = np.sum((out["initial"] @ m)*initial.reshape(4, 2))+sum(pieces)
        self.assertAlmostEqual(value, target, places=8)
        self.assertLess(abs(value-target), np.sum(out["residual"]+out["jumps"])*3.)
        self.assertEqual(len(pieces), out["steps"])

    def test_free_gate(self):
        m = csr_matrix([[2.]])
        args = (m, 0.*m, 0.*m, 0.*m, np.ones(1), 1.)
        out = backward(*args, (0., 1.), .6, 0., 1.e-8, lambda *a: None)
        # Translation of the baseline cancels. Difference translation persists.
        self.assertAlmostEqual(out["initial"][0, 0], 0.)
        self.assertAlmostEqual(out["initial"][2, 0], .5)
        with self.assertRaises(ValueError):
            backward(*args, (1., 1.), .6, 0., 1.e-8, lambda *a: None)
