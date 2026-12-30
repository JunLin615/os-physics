import unittest

import numpy as np

import test_partner_temperature as fixtures
from benchmarks.shoe_partner_feedback import thermal_bins
from benchmarks.shoe_partner_share import _root, split


class TransferSplit(unittest.TestCase):
    def test_single_interval(self):
        self.assertEqual(_root(-1., 3.), [.25, .25])
        self.assertEqual(_root(0., 0.), [0., 1.])
        self.assertIsNone(_root(1., 1.))
        self.assertIsNone(_root(-2., -1.))

    def test_zero_net_does_not_imply_local_zero(self):
        fixtures.PressureHeating.setUpClass()
        rows = fixtures.PressureHeating.rows
        result = split(rows, bins=3)
        q = result["share"]
        self.assertLessEqual(result["platen_only_radius_J"], result["sum_of_radii_J"]+1e-17)
        self.assertGreater(q, 0.)
        self.assertLessEqual(result["zero_share_bounds"][0], q)
        self.assertGreaterEqual(result["zero_share_bounds"][1], q)
        self.assertLess(q, 1.)
        ref, = thermal_bins(rows, 3, 4, q, True)
        self.assertLess(abs(ref["shoe_out_J"]), 1e-16)
        local = np.sum([b["exchange_out_J"][:8] for b in ref["bins"]], axis=0)
        np.testing.assert_allclose(local, result["per_node_J"], atol=1e-16)
        self.assertLess(local.min(), -1e-10)
        self.assertGreater(local.max(), 1e-10)
