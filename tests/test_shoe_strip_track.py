import unittest

import numpy as np

from benchmarks.shoe_strip_track import compare


class RockingTrack(unittest.TestCase):
    def test_two_charts(self):
        r = compare()
        self.assertTrue(r["pair_exceeded"])
        self.assertGreater(r["crossing_bins"], 0)
        self.assertGreater(r["change_L1_J"], 1e-12)
        self.assertLess(r["peak_defect_J"], 1e-21)
        self.assertLess(np.sum(r["uncovered_J"]), 1e-21)
        self.assertAlmostEqual(r["total_J"], r["unsplit_J"], delta=1e-20)
        for key in ("moving_J", "frozen_J"):
            self.assertGreaterEqual(np.min(r[key]), 0.)
            self.assertAlmostEqual(np.sum(r[key]), r["total_J"], delta=1e-21)
