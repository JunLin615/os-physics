import unittest

import numpy as np

from benchmarks.feedback_pair import absorbed
from benchmarks.feedback_pair_domain import boundary, compare, gaps


class Domain(unittest.TestCase):
    def test_law(self):
        r = boundary(4)
        self.assertTrue(r["interior"])
        self.assertGreater(r["u_K"][0], 300.)
        self.assertLess(r["t_K"][1], 360.)
        powers = 60*absorbed(np.linspace(300., 360., 501), 1.)
        self.assertLess(r["rise_K"][0], min(powers))
        self.assertGreater(r["rise_K"][1], max(powers))

    def test_incomplete(self):
        r = compare(levels=6, budget=1)
        self.assertTrue(r["unvisited"])
        self.assertFalse(r["gaps"])
        with self.assertRaises(ValueError):
            boundary(-1)

    def test_overlapping_share_ranges(self):
        rows = [dict(share=s) for s in ([.1, .3], [.05, .2], [.3, .4], [.9, 1.])]
        self.assertEqual(list(gaps(rows)), [(0., .05), (.4, .9)])
