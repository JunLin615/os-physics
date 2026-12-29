import copy
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.gmsh import compare_patch, read


class Loads(unittest.TestCase):
    def setUp(self):
        root = Path(__file__).parents[1]/"examples"
        self.mesh = read((root/"coupon.msh").read_text(), "bench", .001)
        self.loads = json.loads((root.parent/"studies/coupon_loads.json").read_text())
        self.new = copy.deepcopy(self.mesh)

    def test_ramp(self):
        for node in self.new["nodes_m"]:
            node[0] += .005
        r = compare_patch(self.mesh, self.new, "clamp", **self.loads)
        # On the clipped triangle x/L=(1+u)/2, y/L=v/2, u+v<=1.
        # Mean x/L=2/3, mean x²/L²=11/24 and mean xy/L²=5/48.
        self.assertAlmostEqual(r["reference_power_W"], .0002)
        self.assertAlmostEqual(sum(r["rebuilt_power_W"]), .0001)
        self.assertAlmostEqual(r["uncovered_W"], .0001)
        self.assertAlmostEqual(r["balance_W"], 0.)
        np.testing.assert_allclose(r["reference_force_N"], [0, 0, .2])
        np.testing.assert_allclose(r["uncovered_force_N"], [0, 0, .1])
        np.testing.assert_allclose(np.sum(r["rebuilt_loads_N"], axis=0), [0, 0, .1])
        np.testing.assert_allclose(r["reference_moment_Nm"], [.0005, -.001, 0])
        np.testing.assert_allclose(r["rebuilt_moment_Nm"], [.00015625, -.0006875, 0])
        np.testing.assert_allclose(r["uncovered_moment_Nm"], [.00034375, -.0003125, 0])
        for key in ("balance_N", "balance_Nm"):
            np.testing.assert_allclose(r[key], 0, atol=1e-15)

    def test_pure_couple(self):
        for node in self.new["nodes_m"]:
            node[0] += .02
        r = compare_patch(self.mesh, self.new, "clamp",
                          traction_Pa=[[0, -12, 0], [0, 12, 0], [0]*3, [0]*3])
        np.testing.assert_allclose(r["uncovered_force_N"], 0, atol=1e-17)
        np.testing.assert_allclose(r["uncovered_moment_Nm"], [0, 0, 5e-7])
        self.assertAlmostEqual(r["uncovered_force_bound_N"], .0004)
        self.assertEqual(r["rebuilt_node_tags"], [10, 30, 20])

    def test_invalid(self):
        for t in ([[0]*3]*3, [[0]*2]*4, [[0]*3]*3+[[np.nan]*3]):
            with self.assertRaisesRegex(ValueError, "traction"):
                compare_patch(self.mesh, self.new, "clamp", traction_Pa=t)
