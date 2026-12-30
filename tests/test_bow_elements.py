"""Installed guide switches on separate thermal and displacement grids."""
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Elements(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/bow_switch.json").read_text())
        self.case.update(degree=3, thickness_m=.00078)
        self.spec = self.case["switch"]
        self.spec.update(thermal_degree=3, lateral_degree=2, ends_us=[.02, .07], density_kg_m3=2850.,
                         mass_per_s=5e5, film_W_m2_K=0., tangent_N_m3=[0., 4e14],
                         capacity_J_m3_K=2.76e6, conductivity_W_m_K=130., reference_K=310.)
        self.grid = dict(cells=1, order=3, heat_cells=1, heat_order=3)

    def nodal(self):
        switch = {k: v for k, v in self.spec.items() if k not in ("thermal_degree", "lateral_degree")}
        return solve(dict(self.case, switch=dict(switch, grid=self.grid)))

    def test_equivalent_space(self):
        for duration in (0., .05):
            self.spec["duration_us"] = duration
            for patch in (None, [1e-11, .0002, .0002], [.00025, .0002, .0002]):
                self.case["patches_m"] = patch
                expected, actual = solve(self.case), self.nodal()
                self.assertEqual(expected["bow_rad"], actual["bow_rad"])
                self.assertEqual(actual["switch"]["grid"], self.grid)
                for mode in ("coupled", "frozen"):
                    a, b = actual["switch"][mode], expected["switch"][mode]
                    for key in ("initial_rad", "final_static_rad"):
                        self.assertAlmostEqual(a[key], b[key], delta=1e-14)
                    for x, y in zip(a["windows"], b["windows"], strict=True):
                        self.assertNotIn("end_bubbles_K", x)
                        self.assertNotIn("end_center_delta_K", x)
                        self.assertAlmostEqual(x["mean_change_rad"], y["mean_change_rad"], delta=1e-14)
                        np.testing.assert_allclose(x["end_delta_K"], y["end_delta_K"], atol=1e-11, rtol=0.)

    def test_stationary(self):
        self.grid.update(cells=2, order=1, heat_cells=3, heat_order=2)
        self.spec.update(tangent_N_m3=self.case["tangent_N_m3"], duration_us=.05)
        for row in self.nodal()["switch"]["coupled"]["windows"]:
            self.assertEqual(row["mean_change_rad"], 0.)
            self.assertEqual(row["balance_J"], 0.)

    def test_invalid(self):
        self.spec["grid"] = self.grid
        with self.assertRaises(ValueError):
            solve(self.case)
        for grid in (None, {}, dict(self.grid, order=0), dict(self.grid, cells=True),
                     dict(self.grid, heat_order=5), dict(self.grid, heat_cells=1.),
                     dict(self.grid, other=1)):
            self.grid = grid
            with self.assertRaises(ValueError):
                self.nodal()
