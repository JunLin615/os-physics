import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_feedback import study
from benchmarks.fixture_trace_exact import frozen
from benchmarks.fixture_variance import rebalance


class Variance(unittest.TestCase):
    def test_antisymmetric_mode_attains_estimate(self):
        # Two unit bars. Opposite heating excites only the difference mode.
        K = csr_matrix([[1., 0., -1.], [0., 1., -1.], [-1., -1., 2.]])
        H = csr_matrix([[1., 0., 0.], [0., 1., 0.]])
        points = np.array([[.0185, 0., 0.], [.0195, 0., 0.]])
        for load in (0., 1.):
            row = rebalance(K, [2], H[:0], np.empty(0), np.array([1., -1., 0.]),
                            H, points, np.full(2, load), 1)
            self.assertAlmostEqual(row["min_ratio"], 0.)
            self.assertAlmostEqual(row["max_ratio"], .3*load/(1+.1*load))
            self.assertAlmostEqual(row["max_delta_K"], 1/(1+.1*load)-1/(1+.4*load))
            self.assertAlmostEqual(row["lost_WK"], .6*load/(1+.4*load)**2)
            self.assertAlmostEqual(row["energy_WK"], row["upper_WK"])
            self.assertLess(row["closure_K"], 1.e-14)

    def test_pressure_holdout(self):
        run = study("P1", trilinear=True, include_temperature=True, heater_W=1.e-5)
        for trial in frozen(run, [1, 2], variance=True)["rows"]:
            row = trial["weighted"]
            self.assertGreater(row["min_ratio"], -1.e-14)
            self.assertGreater(row["energy_WK"], 0.)
            self.assertLess(row["energy_WK"], row["upper_WK"])
            self.assertLess(row["closure_K"], 1.e-13)
