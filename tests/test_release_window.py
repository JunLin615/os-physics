import unittest

from benchmarks.release_window import OPEN_S, compare, crossing, observe, schedule
from os_physics import solve


class ReleaseWindow(unittest.TestCase):
    def test_sampling(self):
        self.assertEqual(crossing([0, 3], [309, 303]), 2.)
        self.assertEqual(observe([0, 3], [1, 7], 2.), 5.)

    def test_local_refinement(self):
        result = compare(solve(schedule("local")))
        self.assertEqual(result["n"], 32)
        self.assertGreater(result["interval_s"][0], OPEN_S)
        self.assertLess(result["interpolated_error_s"], result["first_open_error_s"])
        self.assertLess(abs(result["interpolation_only_s"]), .0001)
        self.assertGreater(result["interpolated_error_s"], .5)
        self.assertLess(result["propagated_rad"], -1e-6)
