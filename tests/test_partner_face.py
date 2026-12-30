import unittest

import numpy as np

from benchmarks.shoe_partner_depth import study as depth
from benchmarks.shoe_partner_face import chart, hat, study
from benchmarks.shoe_partner_square import motion


class Face(unittest.TestCase):
    def test_hat_restriction(self):
        rows = motion(.002, "reset")
        for n in (1, 2, 3, 5):
            fine, P = chart(rows, n)
            yz = fine[0]["yz_m"]
            for point in ([0., 0.], [.01, .01], [.001, .003], [.007, .002], [.004, .004]):
                value = hat(point, n)
                self.assertGreaterEqual(value.min(), 0.)
                np.testing.assert_allclose(value @ yz, point, atol=1e-16)
                np.testing.assert_allclose(value @ P[:-4, :-4], hat(point, 1), atol=1e-15)

    def test_one_plane(self):
        paths = {"run": motion(.002, "reset")}
        case = study(paths, plane=1, bins=1, consistent=True)["cases"]["run"]
        other = depth(paths, [(2, 2)], capacities=True, bins=1)["cases"]["run"]["depths"][0]
        self.assertAlmostEqual(case["coarse_J"], other["capacity_changes"]["both"]["shoe_out_J"],
                               delta=1e-15)
        self.assertAlmostEqual(case["change_J"], 0., delta=1e-16)
        self.assertLess(case["shared_radius_J"], 1e-18)

    def test_nonnested_motion(self):
        a, b, _ = motion(.002, "reset")
        paths = {"rest": [a, a, a], "motion": [a, b, a]}
        out = study(paths, plane=3, bins=1)
        case = out["cases"]["motion"]
        self.assertLess(case["restriction_W_K"], 1e-13)
        self.assertLess(case["restriction_J"], 1e-16)
        self.assertGreater(abs(case["change_J"]), case["shared_radius_J"])
        pair, = out["pairs"]
        self.assertAlmostEqual(pair["change"]["value_J"], case["change_J"])
        self.assertLess(pair["change"]["radius_J"], pair["coarse"]["radius_J"])
        with self.assertRaises(ValueError):
            study(paths, plane=0)
