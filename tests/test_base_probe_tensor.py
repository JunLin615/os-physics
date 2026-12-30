import unittest

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve

from benchmarks.base_matrix import tensor
from benchmarks.base_probe_tensor import basis, study


class TipQ2(unittest.TestCase):
    def test_surface_basis(self):
        for n in (1, 2):
            for t in (0., .012, .05, .06, .08, .1):
                weights = basis(n, t)
                for power in range(3):
                    self.assertAlmostEqual(weights @ np.linspace(0., .1, 2*n+1)**power, t**power)
        with self.assertRaises(ValueError):
            basis(2, -.001)

    def test_physical_ode(self):
        mass, stiffness, load, _, _ = tensor(1)
        n = len(mass)
        k = solve(mass.astype(float), stiffness.astype(float), assume_a="pos")
        f = solve(mass.astype(float), load.astype(float), assume_a="pos")

        def rhs(t, state):
            u, v = state[:n], state[n:2*n]
            base = [np.interp(t, [0., .011, .040], [0., -.2, 0.]), 0.,
                    np.interp(t, [0., .007, .020], [0., 1., 0.])]
            accel = -k @ (u+.0001*v)-20*v-f @ base
            tip = u.reshape(3, 4, 3, 3)[2, -1]
            # Quadratic weights at y=.08 and z=.06 on a single cell.
            signal = np.array([-.12, .64, .48]) @ tip @ [-.08, .96, .12]
            return np.r_[v, accel, (signal-state[-2])/.005, state[-2]]

        state = np.zeros(2*n+2)
        areas = []
        times = [0., .002, .007, .009, .011, .020, .030]
        for a, b in zip(times, times[1:]):
            sol = solve_ivp(rhs, (a, b), state, method="DOP853", rtol=1e-10, atol=1e-15)
            self.assertTrue(sol.success)
            state = sol.y[:, -1]
            areas.append(state[-1])
        expected = [(areas[2]-areas[0])/.007, (areas[5]-areas[2])/.021]
        np.testing.assert_allclose(study(1)["predicted_m"], expected, atol=1e-14, rtol=0.)
