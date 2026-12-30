import unittest

import numpy as np
from scipy.linalg import expm

from benchmarks.fin_holdout import AREA, C, L, PERIMETER, RHO, network
from benchmarks.fin_refit import fast_limit, refit, response


class FinProfile(unittest.TestCase):
    def test_mesh_and_training(self):
        params = [.1, 40., 10.]
        t = np.array([0., .2, .41, 3., 25., 90., 500.])
        field = network(t, params, 300)
        np.testing.assert_allclose(response(t, params, 300), field[:, :3], atol=1e-10)
        with self.assertRaises(ValueError):
            refit(t, field, 300)
        with self.assertRaises(ValueError):
            response(t, params, 151)
        out = refit(t, field[:, :3], 300)
        self.assertLess(out["pooled_K"], 1e-8)

    def test_lag_on_either_side_at_coincident_pole(self):
        p, h, k = .1, 40., 10.
        rate = h*PERIMETER/AREA/(RHO*C)
        dx = L/150
        t = np.array([0., .21, 7., 180.])
        predicted = response(t, [p, h, k], 150, 1/rate)
        # Constant source -> heater -> rod and constant source -> rod -> sensors.
        a = np.zeros((156, 156))
        lap = np.diff(np.eye(151), axis=0)
        a[:151, :151] = -(lap.T@lap)*k/(RHO*C*dx**2)
        a[[0, 150]] *= 2
        a[:151, :151] -= rate*np.eye(151)
        a[151:155, 151:155] = -rate*np.eye(4)
        a[151, -1] = rate
        a[[152, 153, 154], [0, 7, 14]] = rate
        for heater in (True, False):
            a[0, [151, 155]] = 0
            a[0, 151 if heater else 155] = 2*p/(RHO*C*AREA*dx)
            indices = [0, 7, 14] if heater else [152, 153, 154]
            actual = [expm(a*s)[indices, -1] for s in t]
            np.testing.assert_allclose(predicted, actual, atol=1e-10, rtol=1e-10)

    def test_fast_limit_against_steady_solver(self):
        t = np.array([0., .2, 3., 25., 90., 500.])
        params = [.1, 40., 10.]
        steady = network(None, params, 150)[0, :3]
        y = -np.expm1(-t[:, None]/20)*steady
        result = fast_limit(t, y, 150)
        np.testing.assert_allclose([result["power_over_k_mK"], result["h_over_k_per_m"],
                                    result["lag_s"]], [.01, 4., 20.], rtol=1e-8)
        fast = response(t, np.array(params)*1e7, 150, 20.)
        np.testing.assert_allclose(fast, y, atol=1e-5)
