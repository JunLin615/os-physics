import unittest

import numpy as np

from benchmarks.base_matched import stationary_bounds


class InteriorCandidates(unittest.TestCase):
    def test_incompatible_turns(self):
        row = stationary_bounds([0., .0058, .0152, .03],
                                lambda t: -abs(t-.0058), lambda t: abs(t-.0152))
        self.assertEqual(row["stationary"]["candidates"], [1, 1])
        self.assertEqual(row["stationary"]["possible_pairs"], 0)
        # Allowed skew reaches 8.016 ms along an entire edge.
        lo, hi = row["maximum"]["range_rad"]
        self.assertLessEqual(lo, -.001384)
        self.assertGreaterEqual(hi, -.001384)
        self.assertLess(hi-lo, 1e-11)

    def test_kinks(self):
        row = stationary_bounds([0., .0065, .0145, .03],
                                lambda t: -abs(t-.0065), lambda t: abs(t-.0145))
        self.assertEqual(row["stationary"]["possible_pairs"], 1)
        self.assertLess(row["maximum"]["edge_outer_rad"], -1e-6)
        self.assertGreaterEqual(row["maximum"]["range_rad"][1], 0.)

    def test_smooth_turn_and_flat(self):
        row = stationary_bounds([0., .03], lambda t: -(t-.0065)**2, np.zeros_like)
        self.assertEqual(row["stationary"]["possible_pairs"], 1)
        self.assertGreaterEqual(row["maximum"]["range_rad"][1], 0.)

    def test_strictly_increasing(self):
        row = stationary_bounds([0., .0065, .0145, .03], lambda t: t, lambda t: t)
        self.assertEqual(row["stationary"]["candidates"], [0, 0])
        for name, exact in (("minimum", -.008016), ("maximum", -.007984)):
            lo, hi = row[name]["range_rad"]
            self.assertLessEqual(lo, exact)
            self.assertGreaterEqual(hi, exact)
            self.assertLess(hi-lo, 1e-11)
