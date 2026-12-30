import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_feedback import study
from benchmarks.fixture_trace_exact import frozen, rebalance
from benchmarks.fixture_transfer import BATH


class FrozenBalance(unittest.TestCase):
    def test_two_independent_sinks(self):
        K = csr_matrix([[1., 0., -1.], [0., 1., -1.], [-1., -1., 2.]])
        H = csr_matrix([[1., 0., 0.]])
        G = csr_matrix([[0., 1., 0.]])
        out = rebalance(K, [2], H[:0], H, G, np.array([1.]), np.zeros(3))
        t = 300.1-BATH
        # Move a unit sink between independent unit bars with a common fixed top.
        self.assertAlmostEqual(out["max_delta_K"], t/2)
        self.assertAlmostEqual(out["readout_W"], t/2)
        self.assertAlmostEqual(out["return_W"], 0.)
        self.assertAlmostEqual(out["return_l1_W"], 2*t)
        self.assertAlmostEqual(out["energy_WK"], .75*t**2)
        self.assertAlmostEqual(out["upper_WK"], 1.25*t**2)
        self.assertLess(out["closure_K"], 1e-13)
        with self.assertRaises(ValueError):
            rebalance(K, [2], H[:0], H, G, np.array([-1.]), np.zeros(3))

    def test_actual_trace(self):
        source = study("P1", trilinear=True, include_temperature=True, heater_W=1.e-5)
        rows = frozen(source, [1, 2], resolve=True)["rows"]
        for row in rows:
            out = row["resolved"]
            self.assertLess(abs(out["return_W"]), 1e-14)
            self.assertLess(out["closure_K"], 1e-13)
            self.assertGreater(out["energy_WK"], 0.)
            self.assertLess(out["energy_WK"], out["upper_WK"])
            self.assertLess(abs(out["readout_W"]-row["extra_change_W"]), 1.e-9)
