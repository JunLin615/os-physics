import unittest

import numpy as np

from benchmarks.shoe_balance import budget, compare, quadrature


class Balance(unittest.TestCase):
    def test_polynomial(self):
        grid, nodes, weights, slope = quadrature(4)
        for k in range(1, 8):
            np.testing.assert_allclose(slope@grid**k, k*nodes**(k-1), atol=1e-13)
            self.assertAlmostEqual(weights@nodes**k, 1/(k+1))

    def test_nonlinear_stress(self):
        # Rise t, stress t² on [0,2]. Integrate (300+t)*2t.
        def path(t):
            return np.array([t, np.zeros_like(t)])
        path.ts = np.array([0., .4, 2.])
        def mechanics(x):
            return x**2, np.array([[3.]]), 1.
        coupon = mechanics, np.eye(1), np.array([5.]), np.array([[4.]])
        row = budget([(path, np.array([2.]), 310.)], coupon, 2)
        self.assertAlmostEqual(row["reversible"][0], -1e-4*(1200+16/3))
        self.assertAlmostEqual(row["source"][0], 4.)
        self.assertAlmostEqual(row["bath"][0], 54.)
        self.assertAlmostEqual(row["conduction"][0], -8.)

    def test_heater(self):
        trial, = compare(1, samples=[1], orders=[4])["trials"]
        row, = trial["balance"]
        self.assertLess(row["max_abs_balance_K"], 1e-10)
        self.assertAlmostEqual(row["totals_J"]["conduction"], 0., delta=1e-14)
        self.assertAlmostEqual(row["totals_J"]["source"],
                               trial["corrections"][1]["deposited_J"], delta=1e-18)
