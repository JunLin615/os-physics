import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from benchmarks.voxel_depth import audit, case


class Voxel(unittest.TestCase):
    def setUp(self):
        self.model = json.loads((Path(__file__).parents[1]/"examples/voxel.json").read_text())
        self.calc = self.model["calculation"]
        self.v = self.calc["result"]["volume"]
        self.a, self.b = self.v["power_W"]

    def test_consistent(self):
        result = solve(self.model)
        expected = np.zeros(12)
        for j, cell in enumerate(self.model["tetrahedra"]):
            expected[cell] += (self.a if j < 6 else self.b)/24
        np.testing.assert_allclose(result["nodal_power_W"], expected, rtol=1e-12)
        np.testing.assert_allclose(result["moment_error_W_m"], 0, atol=1e-34)
        self.assertEqual(result["uncovered_indices"], [])

    def test_partial_and_empty(self):
        x = np.array(self.model["nodes_m"])
        x[:, 2] = (x[:, 2]+1e-8)*.75-1e-8
        self.model["nodes_m"] = x.tolist()
        report = solve(self.model)
        np.testing.assert_allclose(report["coverage"], [1, .5])
        self.assertAlmostEqual(report["unmapped_W"]/self.b, .5)
        self.assertAlmostEqual(report["covered_moment_W_m"][2]/self.b*1e9, 7.5)
        self.assertEqual(report["uncovered_indices"], [1])
        problem, _ = case(self.calc, 1)
        problem["structure"]["nodes_m"] = x.tolist()
        with self.assertRaisesRegex(ValueError, "uncovered"):
            solve(problem)
        self.model["nodes_m"] = (x+[2e-8, 0, 0]).tolist()
        result = solve(self.model)
        self.assertEqual(result["mapped_W"], 0)
        self.assertIsNone(result["mapped_centroid_m"])

    def test_oblique_cut(self):
        # The plane x=0 halves each rotated square. For a diamond of
        # semidiagonal d the centroid of the right triangle is x=d/3.
        c = 2**-.5
        axes = np.array([[c, c, 0], [-c, c, 0], [0, 0, 1]])
        self.calc["input"]["axes_bench"] = axes.tolist()
        self.v["edges_m"] = (2e-8*axes).tolist()
        mesh = solve(dict(kind="mesh", frame="bench", shape=[1, 1, 1],
                          origin_m=[0, -2e-8, -1e-8], size_m=[2e-8, 4e-8, 4e-8]))
        result = solve(dict(self.model, nodes_m=mesh["nodes_m"], tetrahedra=mesh["tetrahedra"]))
        np.testing.assert_allclose(result["coverage"], [.5, .5])
        np.testing.assert_allclose(result["mapped_centroid_m"],
                                   [2e-8*c/3, 0, self.v["centroid_m"][2]], atol=1e-20)

    def test_duplicate_even_with_missing_cells(self):
        self.model["tetrahedra"] = self.model["tetrahedra"][:1]*2
        with self.assertRaisesRegex(ValueError, "overlapping"):
            solve(self.model)

    def test_sender(self):
        self.calc["result"]["status"] = "optical_balance_unresolved"
        with self.assertRaisesRegex(ValueError, "resolved"):
            solve(self.model)
        self.calc["result"]["status"] = "volume_only"
        for key, invalid in (("density_W_m3", [1, 2]), ("total_W", 0),
                             ("centroid_m", [0]*3), ("ijk", [[0]*3]*2),
                             ("edges_m", self.v["edges_m"][::-1])):
            with self.subTest(key=key):
                saved = self.v[key]
                self.v[key] = invalid
                with self.assertRaises(ValueError):
                    solve(self.model)
                self.v[key] = saved

    def test_thermal(self):
        a, b = [audit(self.calc, n) for n in (1, 2)]
        for row in (a, b):
            self.assertLess(abs(row["top_mean_K"]-row["analytic_rise_K"]), 1e-10)
        self.assertLess(b["max_error_K"], .5*a["max_error_K"])

    def test_rotated_sender(self):
        model = json.loads((Path(__file__).parents[1]/"examples/voxel_rotated.json").read_text())
        report = solve(model)
        result = model["calculation"]["result"]
        # Independently transform the dense two-cell centroid into bench axes.
        z = 3e-9 + 2e-8*self.b/(self.a+self.b)
        xyz = [1e-6 + .6e-9 - .8*z, 2e-6 + 2e-9, 3e-6 + .8e-9 + .6*z]
        np.testing.assert_allclose(report["mapped_centroid_m"], xyz, rtol=0, atol=1e-20)
        np.testing.assert_allclose(report["coverage"], 1, atol=1e-12, rtol=0)
        self.assertGreater(np.linalg.norm(np.array(xyz)-result["projection"]["centroid_m"]), 9e-9)
        result["optical"]["status"] = "over_budget"
        with self.assertRaisesRegex(ValueError, "convergence"):
            solve(model)

    def test_optical_power(self):
        r = self.calc["result"]
        r["scattering_W"] *= 2
        with self.assertRaisesRegex(ValueError, "balance"):
            solve(self.model)
        r.update(scattering_W=0, extinction_W=0, balance_error_W=0)
        self.calc["input"]["irradiance_W_m2"] = 0
        self.v.update(power_W=[0, 0], density_W_m3=[0, 0], total_W=0, centroid_m=None)
        report = solve(self.model)
        self.assertIsNone(report["mapped_centroid_m"])
        self.assertEqual(report["uncovered_indices"], [])
