from types import SimpleNamespace
import unittest

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from benchmarks.fixture_mass_coupled import check, joint
from benchmarks.fixture_mass_residual import estimate


class CoupledDifference(unittest.TestCase):
    def test_independent_augmented_exponential(self):
        m = csr_matrix([[2., .3], [.3, 1.]])
        k = csr_matrix([[3., -1.], [-1., 4.]])
        c = .12*k
        load, probe = np.array([1., -2.]), np.array([.7, 1.])
        a, b = .46, 1.34

        def exact(alpha):
            matrix = np.zeros((7, 7))
            matrix[:2, 2:4] = np.eye(2)
            matrix[2:4, :2] = -np.linalg.solve(m.toarray(), k.toarray())
            matrix[2:4, 2:4] = -np.linalg.solve(m.toarray(), (c+alpha*m).toarray())
            matrix[2:4, 5] = np.linalg.solve(m.toarray(), load/3.)
            matrix[4, :2] = probe
            matrix[5, 6] = 1.
            return ((expm(matrix*b)-expm(matrix*a))[4, 6])/(b-a)

        result = joint(m, k, c, load, {"probe": probe}, 3., (a, b), .8, 1.e-7)
        out = result["changes"]["probe"]
        target = exact(.8)-exact(0.)
        self.assertAlmostEqual(out["mean_nrad"], target, places=8)
        self.assertLess(abs(out["mean_nrad"]-target), out["combined_radius_nrad"])
        self.assertGreater(out["base_velocity_nrad"], 0.)

    def test_subtract_before_taking_norm(self):
        m = csr_matrix(np.diag([1., 3.]))
        k = csr_matrix([[3., -1.], [-1., 2.]])
        point = np.array([1., .5])
        rigid = np.array([.9, .2])
        out = joint(m, k, .1*k, np.ones(2),
                    dict(point=point, rigid=rigid, residual=point-rigid),
                    1., (.25, .8), .4, 1.e-6)["changes"]
        self.assertAlmostEqual(out["residual"]["mean_nrad"],
                               out["point"]["mean_nrad"]-out["rigid"]["mean_nrad"], places=14)
        self.assertLess(out["residual"]["combined_radius_nrad"],
                        out["point"]["combined_radius_nrad"]+out["rigid"]["combined_radius_nrad"])

    def test_varying_against_scalar_radau(self):
        from scipy.integrate import solve_ivp

        def average(alpha):
            def rhs(t, y):
                u, v, _ = y
                x = t/2.
                k = 2.-.5*x
                return [v, x*(1.+x*(3.+4.*x))-k*u-(alpha+.2*k)*v, u]
            result = solve_ivp(rhs, (0., 1.7), np.zeros(3), method="Radau",
                               rtol=1.e-10, atol=1.e-12, t_eval=(.3, 1.7))
            self.assertTrue(result.success)
            return np.diff(result.y[2])[0]/1.4

        unit = csr_matrix([[1.]])
        target = average(.3)-average(0.)
        row = joint(unit, 2*unit, .4*unit, np.ones(1), {"g": np.ones(1)}, 2., (.3, 1.7),
                    .3, 1.e-8, material=(-.5*unit, .2, np.array([3.]), np.array([4.])))
        delta = row["changes"]["g"]
        self.assertAlmostEqual(delta["mean_nrad"], target, places=9)
        self.assertLess(abs(delta["mean_nrad"]-target), delta["combined_radius_nrad"])

    def test_degree_eight_force_residual(self):
        unit = csr_matrix([[1.]])
        sol = SimpleNamespace(t=np.array([0., 1.]), sol=lambda t: np.array([t**7, 7*t**6]))
        row = estimate(sol, unit, 2*unit, .2*unit, np.zeros(1), {"g": np.ones(1)},
                       1., (0., 1.), affine=(-unit, .1))["g"]
        # M v' + C(t)v + K(t)u = 42 t^5 + 1.4 t^6 + 1.3 t^7 − t^8.
        poly = np.polynomial.Polynomial([0.]*5+[42., 1.4, 1.3, -1.])
        self.assertAlmostEqual(row["energy_nrad"], .5*np.sqrt((poly*poly).integ()(1.)), places=12)

    def test_velocity_jump_transfer(self):
        # Free rigid motion. Unit velocity jump at t=1, gate [0,2].
        sol = SimpleNamespace(t=np.array([0., .5, 1.]), sol=lambda x:
                              np.array([np.maximum(2*x-1, 0.), np.where(x < .5, 0., 2.)]))
        m = csr_matrix([[1.]])
        row = estimate(sol, m, 0*m, 0*m, np.zeros(1), {"p": np.ones(1)},
                       2., (0., 2.), transfer_rate=3.)["p"]
        self.assertAlmostEqual(row["transfer_nrad"], 3./12)
        with self.assertRaises(ValueError):
            check(alpha=0.)
