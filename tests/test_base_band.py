import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.base_band import audit
from benchmarks.base_gauge_bounds import difference_gain


class UnequalBandwidth(unittest.TestCase):
    def test_crossing_kernels(self):
        a, b = np.array([.015, .03, .06]), np.array([.025, .03, .058, .06])
        for ta, tb in ((.003,.012), (.02,.004), (.01,.010000001)):
            def kernel(t, grid, lag):
                return np.exp((t-grid[grid >= t])/lag).sum()/lag/len(grid)
            integral = quad(lambda t: abs(kernel(t,a,ta)-kernel(t,b,tb)), 0., .06,
                            points=np.union1d(a,b), epsabs=1e-10, limit=200)[0]
            self.assertAlmostEqual(difference_gain(a,b,ta,tb), integral)
            self.assertAlmostEqual(difference_gain(b,a,tb,ta), integral)
        with self.assertRaises(ValueError):
            difference_gain(a,b,.005,0.)

    def test_modes_and_clock(self):
        for delay in (-.01, .001, .05):
            row = audit(48, delay)
            for result in row["rows"]:
                self.assertLess(abs(result["error"]), result["interpolation_bound"])
            self.assertAlmostEqual(row["truncation"]-row["truncation_at_sync"],
                                   row["rows"][0]["timing"]-row["rows"][1]["timing"])
        row = audit(64)
        self.assertAlmostEqual(row["truncation"]*1e6, -7.7157632, places=6)
        self.assertAlmostEqual(row["rows"][1]["timing"]*1e6, -10.3629791, places=6)

    def test_controls(self):
        for row in audit(24, 0.)["rows"]:
            self.assertEqual(row["timing"], 0.)
        for row in audit(24, tau_s=.005)["rows"]:
            self.assertEqual(row["bandwidth"], 0.)
            self.assertEqual(row["interaction"], 0.)
        with self.assertRaises(ValueError):
            audit(24, -.011)
