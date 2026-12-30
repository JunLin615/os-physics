from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_clock_box import ideal_grid, study
from benchmarks.base_probe_crossmesh import replay
from benchmarks.base_probe_wave_defect import study as defect


class ApertureBox(unittest.TestCase):
    def test_rational_tip(self):
        grid = ideal_grid(4, 3, "x")
        tip = [grid["nodes_m"][i] for i in grid["node_sets"]["x+"]]
        self.assertEqual({p[1] for p in tip}, {Q(8*j, 100) for j in range(4)})
        self.assertEqual({p[2] for p in tip}, {Q(6*j, 100) for j in range(4)})

    def test_ideal_replay(self):
        result = study([(2, 2, "")], cells=2, divisions=1)
        actual, = replay(result)
        self.assertLessEqual(result["minimum_peak_nm"][0], actual)
        self.assertLessEqual(actual, result["minimum_peak_nm"][1]+1.e-6)
        self.assertEqual(result["shift_step_s"], "1/100000")

    def test_integral_and_speed(self):
        trace = {}
        edges = [0., .0005, .001]
        defect(2, 1, edges=edges, trace=trace)
        self.assertTrue(all(isinstance(x, Q) for x in trace["areas"].ravel()))
        width = Q(edges[1])
        difference = np.diff(trace["areas"], axis=0).ravel()/width
        self.assertGreater(max(abs(difference)), 0)
        self.assertLess(max(abs(difference)), width*trace["speed_m_s"]+2*trace["error_m"])
