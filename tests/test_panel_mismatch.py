import unittest

from benchmarks.panel_mismatch import compare, minimum_error
from benchmarks.panel_scenarios import experiment


class Mismatch(unittest.TestCase):
    def test_minimum_allowance(self):
        table = {"one": [1., 1., 1.], "two": [0., 0., 0.]}
        observed = {"one": 1.3, "two": -.1}
        result = minimum_error(table, observed, [-.5, .5])
        self.assertAlmostEqual(result["error_K"], .2)
        self.assertAlmostEqual(result["bias_K"], .1)
        self.assertAlmostEqual(sum(result["fractions"]), 1.)
        self.assertAlmostEqual(minimum_error(table, observed, [0., 0.])["error_K"], .3)

    def test_delay_mismatch(self):
        observed = experiment(8, 4, 1.e4, .1, .05, .5, wire_J_K=.002, lag_s=.003)
        fast, matched = compare(observed, ny=8, nz=4, capacities=[.002], contrasts=[.5])
        self.assertFalse(fast["joint"]["feasible"])
        self.assertTrue(matched["joint"]["feasible"])
        self.assertLess(matched["minimax"]["error_K"], 1.e-8)
        self.assertGreater(fast["minimax"]["error_K"], .00025)
        low, high = matched["joint"]["fractions"]["bead"]
        self.assertLess(low, .1)
        self.assertGreater(high, .1)
