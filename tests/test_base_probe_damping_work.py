from collections import defaultdict
from fractions import Fraction as Q
import unittest

import numpy as np
from scipy.linalg import solve_continuous_lyapunov

from benchmarks.base_probe_weighted import gain, nonnegative
from benchmarks.base_probe_airy import _project, gradient, transfer
from benchmarks.base_probe_exact_residual import study, lag_gain_squared


class DampingWork(unittest.TestCase):
    def test_uniaxial_optimum(self):
        # T_xx = xi-1 has mean square 4/3 and constant divergence 10/m.
        basis = transfer(0, 0, (0, 0, 0))
        stress = [[{} for _ in range(3)] for _ in range(3)]
        for (i, j, k), v in basis.items():
            if j != 3:
                stress[i][j][k+(0,)] = v
        norm = Q(16, 3)
        self.assertEqual(_project([basis], 1, False)(stress), norm**2/(norm+2))

    def test_traction_and_divergence(self):
        for i in range(3):
            for j in range(i, 3):
                field = transfer(i, j, (1, 2, 3))
                traction, divergence = defaultdict(int), defaultdict(int)
                for (a, b, k), value in field.items():
                    if b == 3:
                        divergence[a, k] -= value
                        continue
                    self.assertEqual(value, field[b, a, k])
                    for key, term in gradient({k: value}, b):
                        divergence[a, key] += term
                    for side in ((1,) if b == 0 else (-1, 1)):
                        traction[a, b, side, k[:b]+k[b+1:]] += side**k[b]*value
                self.assertFalse(any(traction.values()))
                self.assertFalse(any(divergence.values()))

    def test_cubic_minima(self):
        # (x-1)^2(x+2) and a small downward shift.
        self.assertTrue(nonnegative(1, 0, -3, 2))
        self.assertFalse(nonnegative(1, 0, -3, 2-Q(1, 10**12)))
        # x(x-2)^2, positive slope at the origin but later minimum.
        self.assertTrue(nonnegative(1, -4, 4, 0))
        self.assertFalse(nonnegative(1, -4, 3, 0))
        self.assertTrue(nonnegative(1, 1, 0, 0))
        self.assertFalse(nonnegative(1, 1, 1, -1))

    def test_mixed_shift_against_gramian(self):
        self.assertEqual(gain(0, mixed=True), 5000)
        for x in (1., 1000., 10000., 200000., 1e8):
            w = np.sqrt(x)
            a = np.array([[0., w, 0.], [-w, -20-.0001*x, 0.], [200., 0., -200.]])
            for rate in (0, 10, 40, 125, 400):
                gram = solve_continuous_lyapunov(a-rate*np.eye(3), np.diag([0., -x-200000, 0.]))
                self.assertLessEqual(gram[2, 2], gain(rate, mixed=True))

    def test_mixed_impulse_requires_body_force_weight(self):
        self.assertGreater(2*lag_gain_squared(Q(1)), 526)
        result = study(2, 1, 1, 2, airy=1, mass_order=1, average=True)
        for row in result["rows"]:
            self.assertEqual(row["weighted"][0]["gain_per_s"], 5000)
            expected = 5000*Q(row["averaged_work_J_s"])*Q(result["compliance_m_N"])
            self.assertGreaterEqual(Q(row["impulse_radius_m"])**2, expected)
            self.assertGreaterEqual(Q(row["impulse_radius_m"]), Q(row["averaged_bound_m"]))

    def test_decreasing_work(self):
        a, b = [study(2, 1, 1, 2, airy=1, mass_order=q) for q in (0, 1)]
        for x, y in zip(a["rows"], b["rows"], strict=True):
            self.assertGreater(Q(x["work_J_s"]), Q(y["work_J_s"]))
            self.assertEqual(x["trial_m"], y["trial_m"])
