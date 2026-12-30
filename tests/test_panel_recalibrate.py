import math
import unittest

from benchmarks.panel_followup import direct_rise
from benchmarks.panel_mismatch import compare
from benchmarks.panel_volume import model, step, experiment


class Recalibrate(unittest.TestCase):
    def test_fixed_q2(self):
        grid = [3, 4, 4]
        params = dict(depth_contrast=.5, wire_J_K=.002, lag_s=.003, cells=16)
        observed = experiment(*grid, **params)
        fast, matched = compare(observed, q2=grid, cells=16, lags=[0., .003],
                                capacities=[.002], contrasts=[.5])
        self.assertFalse(fast["joint"]["feasible"])
        self.assertTrue(matched["joint"]["feasible"])
        self.assertLess(matched["minimax"]["error_K"], 1.e-9)
        # Same covered power diverted into the bead or lost outside the system.
        on = model(*grid, bead=1., rejected=0., **params)
        off = model(*grid, bead=0., rejected=1., **params)
        for t in (.002, .052, .1):
            self.assertAlmostEqual(direct_rise(matched, t), step(on, t)-step(off, t), places=9)

    def test_detached_power(self):
        for t in (.002, .055):
            result = step(model(2, 4, 4, direct_W=.1, h=0., wire_J_K=0.), t)
            self.assertAlmostEqual(result, -10*math.expm1(-.01*t/.00205), places=10)
        with self.assertRaises(ValueError):
            model(2, 4, 4, direct_W=-.1)
