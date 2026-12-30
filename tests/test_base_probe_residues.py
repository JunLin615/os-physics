import unittest

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.base_probe_residues import check, ramp


class Residues(unittest.TestCase):
    def test_complex_and_real_poles(self):
        t = np.linspace(0., 1., 21)
        for c in (1., 6.):
            def rhs(x, state):
                q, v, lag, area = state
                return v, x-c*v-4*q, 10*(q-lag), lag

            sol = solve_ivp(rhs, (0., 1.), np.zeros(4), method="DOP853", t_eval=t,
                            atol=1e-15, rtol=1e-12, max_step=.01)
            self.assertTrue(sol.success)
            np.testing.assert_allclose(ramp(t, [4.], [c], .1)[:, 0], sol.y[-1], atol=1e-14, rtol=0.)

    def test_repeated_poles(self):
        for c in (4., 5.):
            with self.assertRaises(ArithmeticError):
                ramp([1.], [4.], [c], .25)

    def test_six_witnesses(self):
        row = check(2, per_ms=10, slopes=(1., -1.))
        for part in row["windows"]+[row["second_minus_first"]]:
            for side in ("min", "max"):
                self.assertLess(abs(part["full"][side+"_residue_minus_step_m"]), 1e-14)
