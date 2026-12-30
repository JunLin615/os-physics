from fractions import Fraction as Q
import unittest

from benchmarks.stop_overlap import study
from os_physics._pressure_windows import windows


class Overlap(unittest.TestCase):
    def test_close_cuts(self):
        # The first sample remains positive. Two others enter close
        # together at 0.5 and 0.51, so only one interior split is used.
        runs = windows([1, -1, -51], [1, 0, -1], [1, 1, 49], min_fraction=Q(1, 10))
        self.assertEqual(runs, [[0, Q(1, 2)], [Q(1, 2), 1]])
        self.assertEqual(windows([-99], [-49], [1], min_fraction=Q(1, 10)),
                         [[Q(99, 100), 1]])

    def test_overlapping_bars(self):
        self.assertLess(study(1)["bias_N_s"], -.008)
        self.assertGreater(study(2)["bias_N_s"], .009)
        row = study(1, cut_s=1.e-8)
        self.assertEqual(len(row["windows_s"]), 3)
        self.assertLess(abs(row["bias_N_s"]), 1.e-9)
