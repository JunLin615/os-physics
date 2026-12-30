from fractions import Fraction as Q
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.replay_gap_coupled import _crossings, refine


class GapCrossing(unittest.TestCase):
    def test_first_switch_in_both_directions(self):
        eye = csr_matrix(np.eye(2))
        report = refine(eye*2, np.array([4., 1.]), eye, np.array([6., 5.]), 1., 3, check=True)
        for key, point, expected in (("increase", 0, 1.), ("decrease", 1, .5)):
            # Free positions 2 and 0.5, so the active spring releases
            # at a 1 m change although its present compression is 0.25 m.
            row = report["check"]["gap_change"][key]
            self.assertEqual(row["possible_points"], [point])
            self.assertLessEqual(row["lower_m"], expected)
            self.assertGreaterEqual(row["upper_m"], expected)
            self.assertLess(row["upper_m"]-row["lower_m"], 1.e-12)

    def test_unbounded_and_tied(self):
        d = [Q(1)]*2
        z = [Q(0)]*2
        self.assertEqual(_crossings(d, d, z, z, 1)["possible_points"], [])
        tie = _crossings(d, d, z, z, -1)
        self.assertEqual(tie["possible_points"], [0, 1])
        unknown = _crossings(d, z, z, d, -1)
        self.assertIsNone(unknown["upper_m"])
        self.assertGreater(unknown["lower_m"], 0.)
