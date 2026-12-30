import unittest

import numpy as np

from benchmarks.feedback_pair import absorbed
from benchmarks.feedback_spot_turn import deposit, kernel, perturb, turn


class SpotTurn(unittest.TestCase):
    def test_uniform(self):
        t = np.full(3, 312.)
        q, report, _, _ = deposit(t, 2, 0*kernel())
        self.assertAlmostEqual(sum(q), absorbed(312., .5))
        self.assertAlmostEqual(q[1], q[2])
        self.assertAlmostEqual(report["missed_W"], .5)
        with self.assertRaises(ValueError):
            deposit(t+60, 2, kernel())

    def test_clipped(self):
        seed = [308.6, 312.65, 312.65, 1.2]
        fixed = turn(1, seed, moving=False)
        follow = turn(1, seed)
        self.assertLess(follow["incident_W"], fixed["incident_W"]-.002)
        for row in (fixed, follow):
            self.assertAlmostEqual(row["intercepted_W"]+row["missed_W"], row["incident_W"])
            self.assertLess(max(map(abs, row["residual_W"])), 1e-8)
            self.assertLess(row["singular_W_K"][-1], 1e-8)
            self.assertGreater(row["singular_W_K"][-2], .001)
            self.assertGreater(abs(row["power_projection"]), .01)
            a, b = row["curvature_W_K2"]
            self.assertGreater(abs(a), .001)
            self.assertLess(abs(a/b-1), .0001)
        left, right = perturb(follow)
        self.assertLess(left["final_offset_K"][0], 0)
        self.assertGreater(right["final_offset_K"][0], 0)
