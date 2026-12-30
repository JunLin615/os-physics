import unittest

from benchmarks.fin_joint_clock import compare


class JointTiming(unittest.TestCase):
    def test_clock_profile(self):
        result = compare(delays_s=(.12,))
        grid = result["grid"]
        self.assertEqual(len(grid), 15)
        self.assertEqual(result["joint_best"], 7)
        self.assertEqual(result["separate_best"], [7, 7])
        self.assertEqual(result["joint_within_1uK"], [6, 7, 8])
        self.assertLess(grid[7]["joint_max_uK"], .01)
        for row in grid:
            self.assertEqual(row["joint_max_uK"], max(r["fitted_max_uK"] for r in row["runs"]))
            if row["shift_s"]:
                self.assertGreater(row["joint_max_uK"], 5.)

    def test_individually_compatible(self):
        result = compare(clocks=((.11, 0), (.13, 40)), shifts_s=(0.,),
                         delays_s=(.11, .12, .13), rates_ppm=(0, 20, 40))
        self.assertEqual(result["separate_best"], [0, 8])
        for i, k in enumerate(result["separate_best"]):
            self.assertLess(result["grid"][k]["runs"][i]["fitted_max_uK"], .01)
        self.assertFalse(result["joint_within_1uK"])
        self.assertGreater(result["grid"][result["joint_best"]]["joint_max_uK"], 2.)
