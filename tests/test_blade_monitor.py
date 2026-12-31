import math
import unittest

import numpy as np

from os_physics import examples, solve


class Blade(unittest.TestCase):
    def setUp(self):
        self.case = examples.load("blade_monitor")

    def test_clipping_and_gate(self):
        data = solve(self.case)
        edge, center = data["samples"][1:3]
        self.assertAlmostEqual(edge["reading_rad"][0], math.atan(-.004/3/.1))
        self.assertEqual(edge["near"]["blocked_W"], 0.)
        self.assertEqual(edge["far"]["blocked_W"], .001)
        self.assertEqual(center["far"]["status"], "weak")
        self.assertIsNone(center["reading_rad"])
        self.assertEqual(center["far"]["rays"][1]["status"], "blocked")
        self.assertAlmostEqual(center["far"]["rays"][1]["blocker"]["distance_m"], .15)
        gate = data["exposures"][0]
        self.assertAlmostEqual(gate["far"]["blocked_J"], .002)
        self.assertAlmostEqual(gate["far"]["captured_J"], .006)
        self.assertAlmostEqual(gate["reading_rad"][0], math.atan(-.004/6/.1))

    def test_depth(self):
        for x, expected in [(-.2, [0.,0.]), (-.05, [.002,.002]), (.2, [0.,0.])]:
            for point in self.case["nodes_m"][6:]:
                point[0] = x
            row = solve(self.case)["samples"][2]
            self.assertEqual([row[k]["blocked_W"] for k in ("near", "far")], expected)

    def test_independent_face(self):
        nodes = self.case.pop("nodes_m")
        states = self.case.pop("snapshots")
        for i, name in enumerate(("near", "far", "opaque")):
            indices = slice(3*i, 3*i+3)
            history = []
            for snap in states:
                d = snap["structure"]["displacement_m"][indices]
                history.append(dict(index=snap["index"], time_s=snap["time_s"],
                                    displacement_m=d, rotation=np.eye(3).tolist(),
                                    translation_m=d[0]))
            self.case[name] = dict(frame="bench", points_m=nodes[indices],
                                   triangles=[[0,1,2]], history=history)
        row = solve(self.case)["samples"][1]
        self.assertAlmostEqual(row["rigid_reading_rad"][0], math.atan(-.004/3/.1))
        self.assertAlmostEqual(row["shape_contribution_rad"][0], 0.)
        history[0]["time_s"] = -1
        with self.assertRaisesRegex(ValueError, "time_s"):
            solve(self.case)
