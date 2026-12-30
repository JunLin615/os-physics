import unittest

import numpy as np

from benchmarks.shoe_solid import case
from os_physics.surface_contact import solve


def tilted(level):
    data = case(1, level, 1)
    data["structure"]["fixed"] = list(range(24))
    data["steps"] = [dict(rotation_rad=[[1e-4, 0., -1e-4]], support_m=[[-2.1e-6, 0., 0.]]), {}]
    data["thermal"]["times_s"] = [0., 1., 2.]
    return solve(**data, clip_normal=True, clip_heat=True, pair_limit_m=[3.05e-6])["history"]


class FrontAudit(unittest.TestCase):
    def test_hidden_strip(self):
        start, end = tilted(0)
        self.assertEqual(start["state"], ["open"]*6)
        r = start["resultants"][0]
        self.assertAlmostEqual(r["unsampled_closed_m2"], 1e-5, delta=1e-17)
        self.assertAlmostEqual(r["unsampled_compression_N"], 2.5)
        self.assertAlmostEqual(r["unsampled_shear_cap_N"], .5)
        self.assertAlmostEqual(sum(start["conductance_W_K"]), .025)
        self.assertAlmostEqual(r["pair_audit"]["corner_max_offset_m"], np.sqrt(10.)*1e-6,
                               delta=1e-18)
        self.assertLess(r["pair_audit"]["max_offset_m"], 3.05e-6)
        for h in (start, end):
            audit = h["resultants"][0]["pair_audit"]
            self.assertTrue(audit["exceeded"])
            self.assertFalse(audit["sample_exceeded"])
            self.assertEqual(audit["flagged_m2"], 0.)
            self.assertEqual(h["pair_corner_first_exceeded"].count(0), 2)
        self.assertEqual(end["resultants"][0]["pair_audit"]["corner_max_offset_m"], 0.)

    def test_refine(self):
        start, _ = tilted(2)
        r = start["resultants"][0]
        self.assertTrue(r["pair_audit"]["sample_exceeded"])
        self.assertLess(r["unsampled_closed_m2"], 1e-5)
        self.assertAlmostEqual(r["closed_m2"], 1e-5, delta=1e-17)
        self.assertAlmostEqual(r["force_N"][0], -2.5)
        self.assertAlmostEqual(r["shear_cap_N"], .5)
        self.assertAlmostEqual(r["sampled_shear_cap_N"], 5/9)
        self.assertEqual(r["unsampled_shear_cap_N"], 0.)
        self.assertGreater(np.linalg.norm(r["force_N"][1:]), r["shear_cap_N"])
