import math
import unittest

from benchmarks.friction_release import path
from benchmarks.shoe_release import compare
from os_physics import solve


class Opening(unittest.TestCase):
    def release(self, dy=0., dz=0.):
        data = path("release", 1, "release")
        # Only half of the commanded motion occurs before opening.
        data["steps"][1]["support_m"] = [[2e-6, 3e-6+2*dy, 2*dz]]
        data["friction_heat_to_faces"] = [.25]
        initial, end = solve(data)["history"]
        self.assertAlmostEqual(initial["resultants"][0]["shear_elastic_J"], 4.5e-6, delta=1e-18)
        total = end["resultants"][0]
        self.assertEqual(total["shear_elastic_J"], 0.)
        self.assertAlmostEqual(end["input_J"], .25*total["slip_work_J"], delta=1e-16)
        self.assertAlmostEqual(end["friction_external_W"], .75*total["slip_work_J"], delta=1e-16)
        return total["slip_work_J"], end["slip_m"][0]

    def test_unload_and_reverse(self):
        for dy, loss in [(0., 4.5), (-3., 0.), (3., 9.), (-6., 1.5)]:
            self.assertAlmostEqual(self.release(dy*1e-6)[0], loss*1e-6, delta=1e-16)

    def test_rotating_shear(self):
        # At right angles with equal rates the slip rate in normalized
        # time u is 6 µm / (1+(1-u)^2), cap decays as (1-u).
        loss, slip = self.release(dz=3e-6)
        self.assertAlmostEqual(slip, 1.5e-6*math.pi, delta=1e-16)
        self.assertAlmostEqual(loss, 9e-6*math.log(2), delta=1e-16)

    def test_pair_audit(self):
        old, new = compare(1, 1, 0, limit_m=1e-9)
        self.assertEqual(old["opening_J"], 0.)
        self.assertGreater(new["opening_J"], 0.)
        self.assertIn("unresolved", new)
        self.assertLess(new["imbalance_J"], 1e-10)
