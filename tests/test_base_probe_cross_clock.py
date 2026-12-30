import unittest

import numpy as np

from benchmarks.base_probe_cross_clock import study
from benchmarks.base_probe_staggered import CROSS, evaluate


class FiniteClock(unittest.TestCase):
    def test_difference_vs_residues_including_memory(self):
        grid = study([-10, 10, 0], low=2, high=3, count=9)
        self.assertEqual(len(grid["rows"]), 9)
        reduced, coarse, _ = evaluate(2, 9, pulse=CROSS)
        _, fine, _ = evaluate(3, pulse=CROSS)
        center = grid["rows"][4]
        self.assertEqual(center["shifts_us"], [0., 0.])
        for key, values in (("tail_m", reduced-coarse), ("space_m", coarse-fine),
                            ("difference_m", reduced-fine)):
            np.testing.assert_allclose(center[key], values[-1], rtol=0., atol=1e-16)
        for row in grid["rows"]:
            np.testing.assert_allclose(np.add(row["tail_m"], row["space_m"]),
                                       row["difference_m"], atol=1e-19, rtol=0.)
        for offsets in ([float("nan")], [-14000], [13000], [-9000, 9000]):
            with self.assertRaises(ValueError):
                study(offsets, low=2, high=3, count=9)
