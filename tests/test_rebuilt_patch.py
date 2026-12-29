import copy
from pathlib import Path
import unittest

import numpy as np

from os_physics.gmsh import compare_patch, read


class Rebuilt(unittest.TestCase):
    def setUp(self):
        self.mesh = read((Path(__file__).parents[1]/"examples/coupon.msh").read_text(),
                         "bench", .001)
        self.new = copy.deepcopy(self.mesh)

    def test_remesh(self):
        self.new["nodes_m"].append([.005, .005, 0.])
        self.new["node_tags"].append(91)
        self.new["faces"]["clamp"] = [[2, 4, 0], [4, 1, 0]]
        row = compare_patch(self.mesh, self.new, "clamp", flux_W_m2=[6, 0, 0, 0])
        self.assertTrue(row["within"])
        self.assertEqual(row["rebuilt_node_tags"], [10, 30, 20, 91])
        np.testing.assert_allclose(row["rebuilt_power_W"], 1e-4*np.array([.5, .125, .125, .25]))
        self.assertAlmostEqual(row["uncovered_bound_W"], 0.)

    def test_translated(self):
        for node in self.new["nodes_m"]:
            node[0] += .005
        row = compare_patch(self.mesh, self.new, "clamp", flux_W_m2=[4]*4)
        self.assertFalse(row["within"])
        self.assertAlmostEqual(row["common_m2"], .00005/4)
        self.assertAlmostEqual(row["reference_only_m2"], .00005*.75)
        self.assertAlmostEqual(row["rebuilt_only_m2"], .00005*.75)
        self.assertAlmostEqual(row["uncovered_W"], .00015)
        self.assertAlmostEqual(sum(row["rebuilt_power_W"]), .00005)
        self.assertEqual(row["rebuilt_faces"], [0])

    def test_cancellation_and_registration(self):
        for node in self.new["nodes_m"]:
            node[0] += .02
        row = compare_patch(self.mesh, self.new, "clamp", flux_W_m2=[0, 6, -6, 0])
        self.assertAlmostEqual(row["uncovered_W"], 0.)
        self.assertAlmostEqual(row["uncovered_bound_W"], .0002)
        with self.assertRaisesRegex(ValueError, "frame"):
            compare_patch(self.mesh, dict(self.new, frame="other"), "clamp")
        with self.assertRaisesRegex(ValueError, "reference mesh"):
            compare_patch(self.mesh, self.new, "clamp", flux_W_m2=[0]*3)
        self.new["faces"]["clamp"][0].reverse()
        with self.assertRaisesRegex(ValueError, "winding"):
            compare_patch(self.mesh, self.new, "clamp")
