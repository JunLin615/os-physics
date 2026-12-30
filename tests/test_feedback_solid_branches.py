import unittest

from benchmarks.feedback_solid_branches import attempts, setup


class PrismBranches(unittest.TestCase):
    def test_distinct_temperatures(self):
        system = setup(4, 2, 3)
        rows = list(attempts(system, 4., [307., 311., 313., 361.]))
        self.assertIn("outside", rows[-1]["unresolved"])
        for row, expected, sign in zip(rows[:3], [308.048, 311.758, 315.149], [-1, 1, -1]):
            self.assertAlmostEqual(row["missed_W"], 2.)
            self.assertAlmostEqual(row["midpoint_K"], expected, delta=.001)
            self.assertLess(row["assembly_error_K"], 1e-8)
            self.assertLess(row["midpoint_m"][2], 0.)
            for rate in row["growth_per_s"]:
                self.assertGreater(rate*sign, 0.)
