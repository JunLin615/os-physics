import unittest

from benchmarks.feedback_solid_fold import turn, nearby
from benchmarks.feedback_solid_branches import setup


class PrismTurns(unittest.TestCase):
    def test_depth_shifts_turn(self):
        for depth, sign in [(2, 1), (4, -1)]:
            system = setup(4, depth, 3)
            fold = turn(system, 10.)
            self.assertGreater((fold["incident_W"]-4)*sign, .1)
            self.assertLess(fold["singular"][-1], 1e-7)
            self.assertGreater(fold["singular"][-2], .9)
            self.assertGreater(fold["power_projection_K_W"]*fold["curvature_per_K"][-1], 0.)
            a, b = nearby(system, fold)
            self.assertLess(a["incident_W"], fold["incident_W"])
            self.assertGreater(abs(a["midpoint_K"]-b["midpoint_K"]), .05)
            self.assertLess(a["growth_per_s"][0]*b["growth_per_s"][0], 0.)
            for row in (a, b):
                self.assertLess(row["assembly_error_K"], 1e-8)
