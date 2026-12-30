import unittest

import numpy as np

from benchmarks.fin_holdout import C, D, L, RHO, X
from benchmarks.fin_initial import initial_floor
from benchmarks.fin_rates import RATES, floor


class UniformStart(unittest.TestCase):
    def test_distinct_starts_and_joint_gain(self):
        k = 15.
        q = np.sqrt(4*(39.1085/3.74382)/D+RHO*C*RATES/k)
        ratio = np.cosh(q*(L-X[2]))/np.cosh(q*(L-X[1]))
        rate = 4*(39.1085/3.74382)*k/(D*RHO*C)
        records, starts = [], []
        for initial in (-.2, .3):
            source = 5/(1+30*RATES)
            uniform = initial*RATES/(RATES+rate)
            records.append(np.c_[RATES, .21+source+uniform, -.1+1.03*(ratio*source+uniform),
                                 np.zeros_like(source), np.ones_like(source)])
            starts.append([.21+initial, -.1+1.03*initial])
        data = np.vstack(records)
        out = initial_floor(data, starts, k, shift_mm=0.)
        self.assertLess(out["relaxed_floor_K"], 1e-10)
        self.assertAlmostEqual(out["gain"], 1.03)
        np.testing.assert_allclose(out["initial_near_K"], [-.2, .3], atol=1e-10)
        cold = initial_floor(data, starts, k, shift_mm=0., budget_K=0.)
        self.assertGreater(cold["relaxed_floor_K"], .25)
        self.assertAlmostEqual(cold["relaxed_floor_K"], floor(data, k, initial=starts)["relaxed_floor_K"])

    def test_run_blocks(self):
        data = np.array([[.02, 1., 1., 0., 1.]])
        with self.assertRaises(ValueError):
            initial_floor(data, [[1., 1.], [1., 1.]], 15.)
