import copy
import unittest

import numpy as np

from benchmarks.shoe_partner_common_heat import compare
import test_partner_temperature as fixtures


class CommonHeat(unittest.TestCase):
    @staticmethod
    def paths():
        fixtures.PressureHeating.setUpClass()
        a = copy.deepcopy(fixtures.PressureHeating.rows[0])
        a["partner"]["platen_xyz_m"][:, 1] += 1e-7
        b = copy.deepcopy(a)
        b["partner"]["platen_xyz_m"][:, 0] += 1e-6
        mid = copy.deepcopy(a)
        mid["partner"]["platen_xyz_m"][:, 0] += .5e-6
        return dict(original=[a, b, a], split=[a, mid, b, mid, a])

    def test_unload(self):
        # Each sampled spring has 1e5 Pa preload and releases
        # (1e5)^2/(2e12) J/m² over the final half of unloading.
        cases = compare(self.paths(), bins=2, share=.3, order=2)["cases"]
        for row in cases.values():
            self.assertAlmostEqual(row["work_J"], 5e-7, delta=1e-17)
            energy = np.asarray([t["source_J"] for t in row["history"]])
            np.testing.assert_allclose(energy.sum(axis=1), [0., 5e-7, 0., 0.], atol=1e-17)
            self.assertAlmostEqual(energy[:, :8].sum(), 1.5e-7, delta=1e-17)
            self.assertLess(abs(row["balance_J"]), 1e-20)
            self.assertLess(row["allocation_radius_J"], 1e-20)
        self.assertAlmostEqual(cases["original"]["shoe_out_J"], cases["split"]["shoe_out_J"],
                               delta=1e-20)

    def test_motion_has_uncertain_allocation(self):
        paths = self.paths()
        a, b = fixtures.PressureHeating.rows
        cases = compare({"moved": [a, b, a]}, bins=1, share=.5, order=2)["cases"]
        self.assertGreater(cases["moved"]["allocation_radius_J"], 0.)
        with self.assertRaises(ValueError):
            compare(paths, bins=1)
        with self.assertRaises(ValueError):
            compare(paths, rule="other")

    def test_transfer_support(self):
        from unittest.mock import patch

        from itertools import product

        def response(pair, radius):
            def trace(yz, faces, plate, *args, **kw):
                bias = pair[len(plate)-2]
                return dict(moving_platen_bins_J_m2=[[1.+bias, 1.-bias, 0., 0.]],
                            moving_radius_J_m2=[[radius, radius, 0., 0.]])
            with patch("benchmarks.shoe_partner_common_heat.trace", side_effect=trace):
                return compare({"original": self.paths()["original"]}, bins=1,
                               share=0., order=2)["cases"]["original"]

        # Two bins each have one independent zero-sum pair.
        centre = response([0., 0.], .5)
        delta = max(abs(response(p, 0.)["shoe_out_J"]-centre["shoe_out_J"])
                    for p in product([-.5, .5], repeat=2))
        self.assertGreater(delta, 1e-12)
        self.assertAlmostEqual(delta, centre["allocation_radius_J"], delta=1e-18)
