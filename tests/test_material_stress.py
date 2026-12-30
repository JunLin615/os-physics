import json
import math
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve, mesh


class FixedStress(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/thermal_solid.json").read_text())
        self.case.pop("stress_extrema")
        self.case.pop("stress_limits")
        self.case["mechanics"].pop("thermal_region_weights")
        self.p = [.01, .005, .005]
        self.case["stress_points"] = {str(i): dict(cell=i, point_m=self.p) for i in range(6)}

    def test_diagonal(self):
        for order in (1, 2):
            self.case["mechanics"]["order"] = order
            data = solve(self.case)["mechanics"]
            self.assertNotIn("stress_extrema", data)
            self.assertEqual(self.case["mechanics"]["materials"][0]["alpha_per_K"], 1e-5)
            for row in data["stress_points"].values():
                self.assertEqual(row["source_cells"], [15, 16, 18, 19])
                self.assertEqual(row["rise_K"], 16)
                np.testing.assert_allclose(row["stress_Pa"], [-22.4e6]*3+[0]*3, atol=1e-6)

    def test_quadratic_tension(self):
        grid = mesh.solve(**self.case["target"])
        self.case["mechanics"] = dict(order=2, material_ids=[0]*6,
            fixed=[3*i+j for i in grid["node_sets"]["x-"] for j in range(3)],
            materials=[dict(E_Pa=7e10, nu=0., rho_kg_m3=1000.)],
            gravity_m_s2=[-350000., 0., 0.],
            tractions=[[f, [7e6, 0., 0.]] for f in grid["faces"]["x+"]])
        for row in solve(self.case)["mechanics"]["stress_points"].values():
            for key in ("principal_max_Pa", "von_mises_Pa", "tensor_von_mises_Pa"):
                self.assertAlmostEqual(row[key], 3.5e6, delta=1e-6)

    def test_wrong_side(self):
        self.p[0] = math.nextafter(.01, math.inf)
        with self.assertRaisesRegex(ValueError, "outside"):
            solve(self.case)
        for bad in ({}, {"x": {"cell": -1, "point_m": self.p}}):
            with self.assertRaises(ValueError):
                solve(dict(self.case, stress_points=bad))
