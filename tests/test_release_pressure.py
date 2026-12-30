import math
import unittest

import numpy as np
from scipy.linalg import block_diag

from benchmarks.release_modes import _system
from benchmarks.release_pressure import compare
from benchmarks.release_rejoin import history


class Pressure(unittest.TestCase):
    def setUp(self):
        self.a = (9., 1e6, .0001, 3e-5, "insulated")
        self.b = (1., 1e6, .0001, 1e-5, "insulated")

    def test_midpoint_by_direct_surface_quadrature(self):
        # Assemble the full volume solve and project products at 16
        # equidistant angular points, beyond the highest triple product.
        angles = np.arange(16)*math.tau/16
        E = np.exp(-1j*np.outer(angles, np.arange(-2, 3)))
        c = 1+np.cos(angles)
        H = E.conj().T @ ((5000+10000*c)[:, None]*E)/16
        source = E.conj().T @ (100*(c*c+c))/16
        blocks = []
        for m in range(-2, 3):
            q = m*math.tau/.001
            k, mass, front, _ = _system(self.a, self.b, .001, abs(q), 0., 2, separated=True)
            A = (2000*mass+k).astype(complex)
            A[3:] += 1j*q*.0005*mass[3:]
            blocks.append(A)
        jump = np.array([1., 0., 0., -1., 0., 0.])
        lhs = block_diag(*blocks)+np.kron(H, np.outer(jump, jump))
        rhs = np.kron(source, [.25, 0., 0., .75, 0., 0.])
        origin = 2*np.linalg.solve(lhs, rhs).reshape(5, 6).sum(axis=0).real
        np.testing.assert_allclose(compare(2, 2, 1)["origin_K"], origin[front], atol=1e-15, rtol=0.)

    def test_constant_conductance(self):
        ref = np.zeros(2)
        for m, loss in enumerate([.3125, .375, .0625]):
            step = (.001, 0., -.0005, 0., (1600*loss, 0.))
            ref += history(self.a, self.b, m*math.tau/.001, 8, [step])[0]["surface_K"].real
        errors = []
        for n in (64, 128):
            row = compare(8, 3, n, 25000., 0.)
            self.assertEqual(row["omitted_peak_W_m2"], 0.)
            errors.append(max(abs(row["origin_K"]-ref)))
        self.assertLess(errors[1], .26*errors[0])
        self.assertLess(errors[1], 7e-8)

    def test_balance_does_not_check_truncation(self):
        coarse, fine = [compare(8, n, 64) for n in (2, 8)]
        for row in (coarse, fine):
            self.assertLess(abs(row["residual_J_m2"]), 1e-13)
            self.assertLess(max(row["max_step_defect_J_m2"]), 1e-14)
        self.assertGreater(coarse["omitted_peak_W_m2"], 2.)
        self.assertLess(fine["omitted_peak_W_m2"], 2e-6)
        self.assertGreater(coarse["origin_K"][1]-fine["origin_K"][1], 1e-5)
