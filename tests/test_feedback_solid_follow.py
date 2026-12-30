import unittest

from benchmarks.feedback_solid_follow import follow


class FollowPrism(unittest.TestCase):
    def test_opposite_changes(self):
        for seed, sign in [(307., 1), (311., -1), (313., 1)]:
            report = follow(4, 2, 3, 4., seed)
            self.assertNotIn("unresolved", report)
            first, last = report["trace"][0], report["trace"][-1]
            self.assertLess(last["missed_W"], first["missed_W"])
            self.assertGreater(sign*(last["midpoint_K"]-first["midpoint_K"]), .001)
            self.assertLess(last["assembly_error_K"], 1e-8)
            self.assertIn("frozen_growth_per_s", last)
            self.assertLess(last["change_m"], 1e-14)

    def test_geometry_budget(self):
        r = follow(2, 1, 3, .2, 300.5, iterations=1)
        self.assertEqual(r["unresolved"], "geometry iteration budget")
        self.assertIn("midpoint_K", r["trace"][0])
