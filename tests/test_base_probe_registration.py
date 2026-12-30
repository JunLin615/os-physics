from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_clock_box import ideal_grid
from benchmarks.base_probe_registration import floors, study


class JointRegistration(unittest.TestCase):
    def test_clock_boxes_with_linear_field(self):
        grid = ideal_grid(2, 2, "")
        values = np.array([1000*grid["nodes_m"][i][1] for i in grid["node_sets"]["x+"]])
        projection = np.array([values, values-3, values+1, values+2]), np.array([Q(0)]*2)
        # Unit peak factor forces uniform density. The four clock knots
        # average to 104, 101, 105 and 106 mm before allowances.
        lower, = floors(grid, (104, 81), projection, [[0, 1, 2, 3]], [Q(2)], Q(1), 1, 10)
        self.assertEqual(lower, 98)

    def test_one_trial_and_every_placement(self):
        result = study(n=2, cells=1, levels=1, intervals=1)
        for key in ("single_witness", "common_witness"):
            self.assertEqual(sum(Q(p["mass"]) for p in result[key]), 1)
        self.assertLessEqual(result["minimum_peak_nm"][1], result["fixed_fit_worst_nm"][1])
        self.assertEqual(result["trial_rate_ppm"], -100)
        self.assertTrue(all(x > 0 for x in result["chord_nm"]))

    def test_incomplete_coverage(self):
        with self.assertRaises(ValueError):
            study(z_um=83000)
