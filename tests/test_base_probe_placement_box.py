from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_clock_box import ideal_grid
from benchmarks.base_probe_placement_box import extent, sensitivity, study


class Placement(unittest.TestCase):
    def test_linear_field(self):
        grid = ideal_grid(2, 2, "yz")
        values = []
        for i in grid["node_sets"]["x+"]:
            _, y, z = grid["nodes_m"][i]
            values.append([3000*y, 4000*y, -2000*z])
        data = dict(grids=[grid], traces=[np.array([values], object)], margins=[Q(0)], tail=Q(0))
        for axis, slope in enumerate((5, 2)):
            self.assertEqual(float(sensitivity(data, axis, extent(axis, Q(1, 10)))), slope)
        with self.assertRaises(ValueError):
            study(axis="z", radius_um=1000)

    def test_minimum_and_fixed_fit(self):
        d = study(n=2, cells=1, divisions=1, radius_um=100)
        low, high = d["minimum_peak_nm"]
        a, b = d["fixed_fit_worst_nm"]
        self.assertLessEqual(low, a)
        self.assertLessEqual(high, b)
        self.assertLessEqual(a, b)
        self.assertLessEqual(low, high)
