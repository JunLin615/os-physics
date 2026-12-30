from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_split_readout import shared


class SplitReadout(unittest.TestCase):
    def test_known_offset_difference(self):
        # All pure responses are constant, so the split cannot repair
        # a 1 K discrepancy. Allow 1/8 K on each original observation.
        tables = [[{"a": [0.]*3}], [{"a": [1.]*3}]]
        result = shared(tables, {"a": .5}, .125, bias=1.)
        self.assertEqual(result["minimum_offset_allowance_K"], [.375]*2)
        self.assertEqual(sum(map(F, result["solid_bead_rejected"])), 1)
        for e in (.25, .375, .5):
            r = shared(tables, {"a": .5}, .125, bias=1., offset_error=e)
            self.assertEqual(r["minimum_reading_allowance_K"], [.5-e]*2)
            self.assertEqual(r["exceeds_allowance"], e < .375)

    @patch("benchmarks.panel_split_readout.optimize", return_value=None)
    def test_no_basis(self, _):
        tables = [[{"a": [0., 0., 0.]}]]*2
        self.assertIn("unresolved", shared(tables, {"a": .5}, 0.))
        with self.assertRaises(ValueError):
            shared(tables, {"a": 0.}, 0., offset_error=-.1)
