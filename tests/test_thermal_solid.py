import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class ThermalSolid(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1]/"examples/thermal_solid.json"
        self.data = json.loads(path.read_text())

    def test_clamped_and_signed_contrast(self):
        for sign in (1, -1):
            t = [10+sign*(v-10) for v in self.data["rise_K"]]
            r = solve(dict(self.data, rise_K=t))
            a = r["mechanics"]
            self.assertEqual(a["stress_location"], "cell_average")
            self.assertAlmostEqual(a["elastic_energy"]["solid_J"], .004396)
            inner = a["thermal_regions"]["inner"]
            self.assertAlmostEqual(inner["resolved_rise_K"], 10+sign*4.75)
            self.assertAlmostEqual(inner["resolved_stress_Pa"][0], -14e6-sign*6.65e6)
            self.assertAlmostEqual(inner["stress_Pa"][0], -14e6)
            diff = a["thermal_region_weights"]["contrast"]
            self.assertAlmostEqual(diff["resolved_stress_Pa"][0], -sign*6.65e6)
            self.assertAlmostEqual(diff["resolved_rise_K"], sign*4.75)

    def test_free_and_partial_constraints(self):
        options = self.data["mechanics"]
        options.update(fixed=[0, 1, 2, 4, 5, 8], midpoint_axes=[])
        r = solve(self.data)["mechanics"]
        self.assertGreater(abs(np.asarray(r["displacement_m"])).max(), 1e-7)
        self.assertEqual(r, solve(dict(self.data, fit=True))["mechanics"])
        options.pop("midpoint_axes")
        options["order"] = 1
        r = solve(self.data)["mechanics"]
        diff = r["thermal_region_weights"]["contrast"]
        self.assertAlmostEqual(diff["resolved_stress_Pa"][0], -6.65e6)
        self.data.pop("thermal_regions")
        options.pop("thermal_region_weights")
        self.assertEqual(solve(self.data)["mechanics"]["reaction_N"], r["reaction_N"])

    def test_no_ambiguous_input(self):
        for key in ("nodes_m", "thermal_regions", "cell_covariance_K", "delta_K", "frame"):
            with self.assertRaises(ValueError):
                solve(dict(self.data, mechanics={**self.data["mechanics"], key: None}))
