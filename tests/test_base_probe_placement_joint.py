from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_clock_box import ideal_grid
from benchmarks.base_probe_placement_box import extent
from benchmarks.base_probe_placement_joint import curvature, projection, study


class Jumps(unittest.TestCase):
    def test_clipped_edge(self):
        box = extent(0, Q(1))
        self.assertEqual(projection((Q(-30), Q(-5)), (Q(30), Q(5)), 0, box), 8)
        self.assertEqual(projection((Q(-10), Q(-6)), (Q(-10), Q(-2)), 0, box), 2)

    def test_absolute_value(self):
        grid = ideal_grid(2, 2, "yz")
        values = np.array([[[abs(1000*grid["nodes_m"][i][1]-120), Q(0), Q(0)]
                            for i in grid["node_sets"]["x+"]]], object)
        # Uniform density. Moving |y−120| across a 48 mm detector
        # gives second derivative 2/48 while the fold is inside.
        bound = curvature(grid, values, Q(0), 0, extent(0, Q(1)), 1)
        self.assertGreaterEqual(bound, Q(1, 24))
        self.assertAlmostEqual(float(bound), 1/24)
        self.assertEqual(curvature(grid, values, Q(0), 1, extent(1, Q(1, 10)), 1), 0)

    def test_common_fit(self):
        d = study(n=2, cells=1, divisions=1)
        self.assertGreater(d["triangles"], 6)
        self.assertLessEqual(d["minimum_peak_nm"][0], d["fixed_fit_worst_nm"][0])
        self.assertLessEqual(d["minimum_peak_nm"][1], d["fixed_fit_worst_nm"][1])
