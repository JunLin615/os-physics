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
        lower, upper = np.array(result["balanced_node_bounds_J"]).T
        self.assertTrue(np.all(lower <= local+1e-16))
        self.assertTrue(np.all(local <= upper+1e-16))
        self.assertLess(local.min(), -1e-10)
        self.assertGreater(local.max(), 1e-10)

    def test_integrated_exchange_adjoint(self):
        from benchmarks.shoe_partner_adjoint import terminal
        fixtures.PressureHeating.setUpClass()
        rows = fixtures.PressureHeating.rows
        weights = np.vstack([np.eye(8), np.ones(8)])
        result = terminal(rows, 3, share=.2, projected=True, exchange_weights=weights)
        ref, = thermal_bins(rows, 3, 4, .2, True)
        local = np.sum([b["exchange_out_J"][:8] for b in ref["bins"]], axis=0)
        np.testing.assert_allclose(result["weighted_exchange_J"], weights @ local,
                                   rtol=0., atol=1e-16)
        self.assertAlmostEqual(result["exchange_radius_J"][-1],
                               result["shoe_storage_radius_J"], delta=1e-16)
        self.assertGreater(result["exchange_radius_J"][-1], 0.)
        with self.assertRaises(ValueError):
            terminal(rows, 3, exchange_weights=weights.T)

    def test_timing_on_common_clock(self):
        from benchmarks.shoe_partner_timing import compare
        fixtures.PressureHeating.setUpClass()
        rows = fixtures.PressureHeating.rows
        results = compare(rows, 2)["cases"]
        for label, bins in (("coarse", 2), ("fine", 4)):
            ref = split(rows, bins)
            self.assertAlmostEqual(results[label]["share"], ref["share"], delta=1e-13)
            np.testing.assert_allclose(results[label]["per_node_J"], ref["per_node_J"],
                                       atol=1e-16, rtol=0.)
        for case in results.values():
            self.assertLess(case["max_nodal_residual_J"], 1e-15)
            self.assertLess(abs(sum(case["per_node_J"])), 1e-15)
        with self.assertRaises(ValueError):
            compare(rows, True)
