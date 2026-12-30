import unittest
from unittest.mock import patch

from benchmarks.panel_sample_design import energy_boundary


class Plateau(unittest.TestCase):
    def test_plateau_and_active_sources(self):
        fixed = [([1, 0], 1), ([-1, 0], -1)]
        lines = [[[(2, 0), (0, 4)]], [[(4, 0), (0, 1)]]]

        def run(x):
            return energy_boundary(fixed, [[[x, 0]], [[0, 0]]], lines, [.1])

        r = run(7)
        self.assertTrue(r["plateau_separated"])
        self.assertEqual(r["plateau_extra_radius_K"], [.5, .5])
        self.assertEqual(r["active"], [dict(time_s=.1, left=0, right=1,
                                             left_energy=False, right_energy=False)])
        r = run(5)
        self.assertEqual(r["minimum_J"], [9., 9.])
        self.assertEqual(r["active"], [dict(time_s=.1, left=0, right=1,
                                             left_energy=False, right_energy=True)])
        with patch("benchmarks.panel_sample_design.optimize", return_value=None):
            self.assertNotIn("plateau_separated", run(7))
