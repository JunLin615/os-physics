import unittest

import numpy as np

from benchmarks.feedback_pair import absorbed
from benchmarks.feedback_spot_turn import compare_facets, deposit, kernel, turn


class EdgeTurn(unittest.TestCase):
    def test_flat_local_s(self):
        load, report, rays, _ = deposit(np.full(3, 312.), 2, 0*kernel(), curved=True)
        self.assertTrue(all(r["polarization"] == "s" for r in rays))
        self.assertAlmostEqual(sum(load), absorbed(312., .5))
        self.assertAlmostEqual(report["intercepted_W"], .5)
        self.assertAlmostEqual(load[1], load[2])

    def test_compare_at_same_temperature(self):
        row = turn(2, [306., 309., 309., 1.6], h=.001, curved=True)
        self.assertAlmostEqual(row["incident_W"], 1.609587, places=5)
        self.assertAlmostEqual(row["intercepted_W"], row["incident_W"]*row["curved_fraction"])
        self.assertLess(max(map(abs, row["residual_W"])), 1e-8)
        bad, coarse, fine = compare_facets(row, [0, 1, 8])
        self.assertIn("unresolved", bad)
        self.assertLess(abs(fine["intercepted_delta_W"]), abs(coarse["intercepted_delta_W"]))
