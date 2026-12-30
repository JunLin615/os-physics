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

    def test_rational_clock_rectangle(self):
        from benchmarks.base_probe_clock_box import clock
        shifts, rates, tiles, factor = clock(4, 1000, 2)
        self.assertEqual(len(tiles), 8)
        self.assertEqual(set(rates), {Q(-1, 1000), Q(0), Q(1, 1000)})
        self.assertEqual(max(shifts), Q(1, 50000))
        self.assertGreater(factor, clock(4, 0, 2)[-1])
        self.assertEqual(factor, 4*clock(8, 1000, 4)[-1])
        with self.assertRaises(ValueError):
            clock(4, -1, 2)

    def test_affine_native_comparison(self):
        result = study([(2, 1, "")], cells=1, divisions=1, rate_ppm=1000, rate_cells=1,
                       green_bound=True)
        self.assertLess(result["green_error_nm"], 1.e-9)
        self.assertEqual(abs(result["witness_ppm"]), 1000.)
        np.testing.assert_allclose(replay(result), result["witness_peaks_nm"], atol=1.e-6, rtol=0.)

    def test_local_chords_use_interior_for_rate_only(self):
        from benchmarks.base_probe_clock_box import clock, local_chords
        from benchmarks.base_probe_wave_drag import EDGES

        pieces = [(Q(0), Q(1, 2000), Q(0)), (Q(1, 2000), Q(1, 1000), Q(1)),
                  (Q(1, 1000), Q(1, 200), Q(0))]
        for ppm in (0, 1000):
            shifts, rates, tiles, factor = clock(2, ppm, 2)
            times = [[Q(t)*(1+r)+d for t in EDGES] for d, r in zip(shifts, rates, strict=True)]
            margins = local_chords(pieces, tiles, shifts, rates, times)
            self.assertLess(max(margins), factor*10**9)
            self.assertEqual(min(margins) > 0, bool(ppm))
