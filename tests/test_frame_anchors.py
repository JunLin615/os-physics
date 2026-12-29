import json
import unittest
from pathlib import Path

import numpy as np

from os_physics import solve
from os_physics.frame import assemble


class AnchorTest(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1] / "examples/frame_anchors.json"
        self.case = json.loads(path.read_text())
        self.tip = self.case["anchors"]["tip"]

    def test_spring(self):
        r = solve(self.case)
        # Equal member and foundation stiffness share the net axial load.
        self.assertAlmostEqual(r["displacement_m_rad"][1][0], (20-100)/(2*2e7))
        self.assertAlmostEqual(r["spring_N_Nm"][1][0], 40)
        self.assertAlmostEqual(r["reaction_N_Nm"][0][0], -60)
        self.assertAlmostEqual(r["axial_stress_Pa"][0], 60/1e-4)
        self.tip["spring"][0] = -1
        with self.assertRaisesRegex(ValueError, "nonnegative"):
            solve(self.case)

    def test_pretension(self):
        self.tip.pop("spring")
        self.tip.pop("load_N_Nm")
        released = solve(self.case)
        self.assertAlmostEqual(released["displacement_m_rad"][1][0], -100/2e7)
        self.assertAlmostEqual(released["axial_stress_Pa"][0], 0)
        self.tip["fixed_axes"] = [0]
        held = solve(self.case)
        self.assertAlmostEqual(held["axial_stress_Pa"][0], 100/1e-4)

    def test_reordered(self):
        self.case["nodes_m"] = [[1, 0], [0.0000005, 0]]
        r = solve(self.case)
        self.assertEqual(r["anchors"]["tip"]["node"], 0)
        self.assertEqual(r["anchors"]["clamp"]["node"], 1)
        self.assertAlmostEqual(r["anchors"]["clamp"]["distance_m"], .5e-6)
        self.case.pop("kind")
        self.case.pop("metadata")
        K, _, F, free, _ = assemble(**self.case)
        np.testing.assert_array_equal(free, [0, 1, 2])
        self.assertAlmostEqual(F[0], -80)
        self.assertAlmostEqual(K[0, 0], 2e7 + 2e7/(1-.5e-6))

    def test_detached_or_ambiguous(self):
        self.case["nodes_m"] = [[0, 0], [1.01, 0]]
        with self.assertRaisesRegex(ValueError, "tip matches 0"):
            solve(self.case)
        self.case["nodes_m"] = [[0, 0], [1, 0], [1.0000005, 0]]
        with self.assertRaisesRegex(ValueError, "tip matches 2"):
            solve(self.case)
