import unittest

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import csr_matrix

from benchmarks.fixture_mass_tube import check, propagate
from benchmarks.fixture_mass_weight import weigh


class WeightedGate(unittest.TestCase):
    def test_forward_moving_comparison(self):
        m = csr_matrix([[1.]])
        op = dict(mass=m, stiffness=m, bulk=m, stiffness_change=0.*m, trace=m, pads=0.*m)
        gate, alpha = (.2, 1.), .2

        def mean(damping, moving):
            def rhs(t, y):
                u, v, _ = y
                return v, 2*t-u-damping*v-moving*max(u-.1, 0.), u
            sol = solve_ivp(rhs, (0., 1.), np.zeros(3), t_eval=gate, method="Radau",
                            rtol=1.e-11, atol=1.e-13)
            self.assertTrue(sol.success)
            return np.diff(sol.y[2])[0]/.8

        def difference(moving):
            return mean(alpha, moving)-mean(0., moving)

        effect = abs(difference(True)-difference(False))
        # Unit spring with ramp 2t. Passive energy gives |v| <= t²
        # and the linear difference sees a driver bounded by alpha*t².
        paths, history = ([], []), []
        for i in range(50):
            t = (i+1)/50
            for path, value in zip(paths, (t**3/3, alpha*t**4/12)):
                path.append((i/50, .02, np.array([value]), 0., 0.))
        out = propagate(paths, np.ones(1), [(.1, np.zeros(1)), (1., np.ones(1))],
                        alpha, gate, history=history)
        row = weigh(op, np.ones((1, 1, 1)), np.ones(1), 1., gate, alpha, 0.,
                    1.e-9, history, None, 0.)
        self.assertGreater(effect, 1.e-6)
        self.assertGreater(row["radius_nrad"], effect)
        self.assertLess(row["radius_nrad"], out["mean_error_sqrtkg_m"])
        self.assertTrue(all(x > 0. for x in row["contact_nrad"]))
        with self.assertRaises(ValueError):
            check(adjoint=1.e-8)
        with self.assertRaises(ValueError):
            propagate([], 1., [(1., 0.)], .3, gate)

    def test_restrict_degree_seven(self):
        from benchmarks.fixture_mass_weight import restrict
        from math import comb

        coeff = np.arange(16.).reshape(2, 8)**2

        def evaluate(values, t):
            return sum(values[:, i]*comb(7, i)*t**i*(1-t)**(7-i) for i in range(8))

        small = restrict(coeff, .3, .8)
        for t in (0., .2, .5, .8, 1.):
            np.testing.assert_allclose(evaluate(small, t), evaluate(coeff, .3+.5*t))

    def test_linear_cut_and_common_start(self):
        # Baseline driven by a common static force and an extra spring, released
        # from equilibrium. A ramp moves both exact and reconstructed systems.
        m = csr_matrix([[1.]])
        op = dict(mass=m, stiffness=m, bulk=m, stiffness_change=0.*m, trace=m, pads=0.*m)
        gate, alpha = (.15, 1.), .3
        paths, history = ([], []), []
        for i in range(20):
            t = (i+1)/20
            for path, value in zip(paths, (t**3/6, alpha*t**4/24)):
                path.append((i/20, .05, np.array([value]), 0., 0., value))
        out = propagate(paths, np.ones(1), [(2., np.zeros(1))], alpha, gate, history=history,
                        force=.03, tangent=.2, initial=(.025, .025))
        self.assertNotIn("unresolved", out)
        cut = dict(equilibrium=dict(elastic_sqrtJ=[0., .025]),
                   static_residual_sqrtkg_m_s2=.02, force_error_sqrtkg_m_s2=.01)
        row = weigh(op, np.ones((1, 1, 1)), np.ones(1), 1., gate, alpha, 0.,
                    1.e-8, history, cut, 0.)

        def solve(active, damping):
            def rhs(t, y):
                u, v, _ = y
                return v, t-u+active*(.03-.2*u)-damping*v, u
            sol = solve_ivp(rhs, (0., 1.), [.025*active, 0., 0.], t_eval=gate,
                            method="Radau", rtol=1.e-11, atol=1.e-13)
            self.assertTrue(sol.success)
            return np.diff(sol.y[2])[0]/.85

        effect = (solve(1, alpha)-solve(1, 0.))-(solve(0, alpha)-solve(0, 0.))
        self.assertGreater(abs(effect), 1.e-6)
        self.assertLess(abs(effect), row["radius_nrad"])
        self.assertGreater(row["initial_nrad"], 0.)
        self.assertGreater(row["stationary_nrad"], 0.)
        self.assertGreater(min(row["tangent_nrad"]), 0.)
