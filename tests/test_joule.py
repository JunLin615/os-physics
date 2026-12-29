import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Joule(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/heater.json").read_text())
        self.thermal = self.case["thermal"]
        self.trace = self.thermal["additional_sources"]["trace"]
        self.spec = self.trace["joule"]

    def test_strip(self):
        self.spec["fixed_V"] = dict(ground=-1000, drive=-999)
        result = solve(self.case)
        fields = result["fields"]
        electric = fields["additional_projections"]["trace"]
        self.assertAlmostEqual(electric["total_W"], 1.)
        self.assertAlmostEqual(electric["balance_W"], 0.)
        self.assertAlmostEqual(electric["balance_A"], 0.)
        self.assertAlmostEqual(electric["residual_A"], 0.)
        self.assertAlmostEqual(sum(fields["sink_W"]), 1.)
        self.assertAlmostEqual(result["anchors"]["middle"]["mean_temperature_K"], 302.5)
        np.testing.assert_allclose(np.asarray(electric["current_density_A_m2"])-[-1e5, 0, 0],
                                   0, atol=1e-7)
        self.assertEqual(solve(result["case"])["temperature_K"], fields["temperature_K"])

    def test_series(self):
        self.case["parts"]["strip"]["size_m"][0] = .01
        self.case["parts"]["tip"] = dict(self.case["parts"]["strip"],
                                         origin_m=[.01, 0, 0], material="second")
        self.case["materials"]["second"] = self.case["materials"]["film"]
        self.case["bonds"] = [["strip", "x+", "tip", "x-"]]
        self.case["anchors"]["drive"]["part"] = "tip"
        self.spec["conductivity_S_m"]["second"] = 1000
        self.thermal["conductivity_W_mK"]["second"] = 100
        result = solve(self.case)
        electric = result["fields"]["additional_projections"]["trace"]
        self.assertAlmostEqual(electric["terminal_W"], 2/3)
        power = np.array(electric["cell_power_W"])
        self.assertAlmostEqual(power[np.array(result["cell_parts"])=="tip"].sum(), 4/9)
        self.spec["conductivity_S_m"]["second"] = 0
        with self.assertRaisesRegex(ValueError, "conducting"):
            solve(self.case)
        self.spec["fixed_V"].pop("drive")
        electric = solve(self.case)["fields"]["additional_projections"]["trace"]
        self.assertIsNone(electric["potential_V"][-1])
        self.assertAlmostEqual(electric["total_W"], 0)

    def test_pulse(self):
        self.thermal.update(times_s=[0, .5, 1], initial_K=300, capacity_J_m3K={"film": 2e6})
        self.trace["power_scale"] = [.25, 0]
        on, off = solve(self.case)["fields"]["intervals"]
        self.assertAlmostEqual(on["source_J"]["trace"], .125)
        self.assertAlmostEqual(off["source_J"]["trace"], 0)
        self.assertLess(off["stored_J"], 0)
        for step in (on, off):
            self.assertAlmostEqual(step["imbalance_J"], 0)

    def test_floating(self):
        self.case["parts"]["floating"] = dict(self.case["parts"]["strip"], origin_m=[1, 0, 0])
        with self.assertRaisesRegex(ValueError, "fixed_V"):
            solve(self.case)
