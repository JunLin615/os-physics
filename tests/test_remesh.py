import unittest

import numpy as np

from os_physics import examples, remesh


class Remesh(unittest.TestCase):
    def setUp(self):
        self.case = examples.load("analysis/remesh")

    def test_physical_point(self):
        row = remesh.solve(**self.case)
        self.assertTrue(row["within"] and row["solved"])
        spot = row["observations"]["spot"]
        self.assertEqual(spot["rebuilt"]["tags"], [30, 60, 50])
        np.testing.assert_allclose(spot["reference"]["weights"], [.3, .2, .5])
        np.testing.assert_allclose(spot["rebuilt"]["weights"], [.1, .4, .5])
        np.testing.assert_allclose(spot["change_m"], 0., atol=1e-19)
        self.assertLess(spot["rebuilt"]["displacement_m"][2], 0.)

    def test_settings(self):
        b = self.case["rebuilt"]
        b["fixed_axes"]["clamp"] = [1]
        b["pressure_Pa"]["loaded face"] *= -1
        row = remesh.solve(**self.case)
        self.assertFalse(row["solved"])
        self.assertFalse(any(p["within"] for p in row["patches"].values()))

    def test_outside(self):
        self.case["observations"]["spot"]["point_m"][0] -= .02
        row = remesh.solve(**self.case)
        self.assertFalse(row["within"])
        self.assertIsNone(row["observations"]["spot"]["rebuilt"])

    def test_lost_label(self):
        b = self.case["rebuilt"]["mesh"]
        b["text"] = b["text"].replace("clamp", "support")
        row = remesh.solve(**self.case)
        self.assertFalse(row["solved"])
        self.assertEqual(row["patches"]["clamp"]["reason"], "missing patch")

    def test_moved_support(self):
        b = self.case["rebuilt"]["mesh"]
        del b["expected"]
        b["placement"]["origin_m"][2] += .001
        row = remesh.solve(**self.case)
        self.assertFalse(row["within"])
        self.assertIn("reason", row["patches"]["clamp"])
