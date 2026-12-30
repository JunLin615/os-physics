from fractions import Fraction as F
import unittest

from benchmarks.panel_fraction_readout import compare


class FractionReadout(unittest.TestCase):
    def test_one_channel_can_hide(self):
        # First hypothesis needs bead=.25, second needs rejected=.875.
        # With independent splits, each fraction difference can be
        # observed through its own symmetric error interval.
        d = dict(observations_K={"a": .25}, allowance_K=0.,
                 tables_K=[[{"a": [0., 1., 0.]}], [{"a": [2., 2., 0.]}]])
        r = compare(d, 0., bias=0.)
        self.assertEqual(r["minimum_fraction_allowance"], [.0625]*2)
        for v in r["solid_bead_rejected"]:
            self.assertEqual(sum(map(F, v)), 1)
        self.assertEqual(compare(d, 0., ["solid"], bias=0.)["minimum_fraction_allowance"], [0., 0.])
        with self.assertRaises(ValueError):
            compare(d, 0., [])

    def test_difference_halved(self):
        d = dict(observations_K={"a": .25}, allowance_K=.03125,
                 tables_K=[[{"a": [0., 1., 0.]}], [{"a": [1., 0., 1.]}]])
        r = compare(d, 0., ["bead"], bias=0.)
        self.assertEqual(r["minimum_fraction_allowance"], [.21875]*2)
        r = compare(d, 0., ["bead"], reserve=.03125, bias=0.)
        self.assertEqual(r["minimum_fraction_allowance"], [.25]*2)
