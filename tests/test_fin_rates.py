import unittest

import numpy as np

from benchmarks.fin_holdout import C, D, L, RHO, X
from benchmarks.fin_rates import floor, RATES
from benchmarks.fin_ratio import weights


class CommonRates(unittest.TestCase):
    def test_shared_calibration_and_positions(self):
        q = np.sqrt(4*(39.1085/3.74382)/D+RHO*C*RATES/15)
        r = np.cosh(q*(L-X[2]+.0004))/np.cosh(q*(L-X[1]-.0003))
        def run(a):
            return np.c_[RATES, a+.25, r*1.04*a-.1, np.zeros_like(a), np.ones_like(a)]
        data = np.vstack([run(1/(1+RATES)), run(10/(1+20*RATES))])
        self.assertLess(floor(data, 15., .4)["relaxed_floor_K"], 1e-10)
        self.assertGreater(floor(data, 15.)["relaxed_floor_K"], .01)

    def test_exact_single_constraint(self):
        # With known offsets/gains and a fast rod the largest allowed
        # correction to b-r*a is (1+r)*(tail+mass*e).
        q = np.sqrt(4*(39.1085/3.74382)/D)
        r = np.cosh(q*(L-X[2]))/np.cosh(q*(L-X[1]))
        data = np.array([[.1, 2., 2*r+.3, .01, .9]])
        out = floor(data, np.inf, gain_radius=0., offset_K=0.)
        self.assertAlmostEqual(out["relaxed_floor_K"], (.3/(1+r)-.01)/.9, places=11)
        self.assertLess(out["max_violation_K"], 1e-10)

    def test_rates(self):
        w = weights([0., 1., 1.25], "linear", RATES)
        np.testing.assert_allclose(w.sum(axis=1)*RATES, -np.expm1(-1.25*RATES))
        for rates in ([], [-1], [np.nan]):
            with self.assertRaises(ValueError):
                weights([0., 1.], "linear", rates)
