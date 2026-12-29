import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Flux(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]/"examples/thermal_parts.json").read_text())
        self.t = self.case["thermal"]
        del self.t["illuminated"]
        self.flux = dict(anchor="heater", source="synthetic cooler", inward_W_m2=-10000)
        self.t.update(absorption=None, additional_sources=dict(cooler=dict(surface_flux=self.flux)))

    def test_cooling(self):
        r = solve(self.case)
        self.assertAlmostEqual(r["anchors"]["heater"]["mean_temperature_K"],270)
        self.assertAlmostEqual(r["fields"]["source_W"]["cooler"],-1)
        self.assertAlmostEqual(r["fields"]["balance_W"],0)

    def test_dipole(self):
        self.flux.update(origin_m=[.02,0,0],gradient_W_m3=[0,2e6,0])
        for n in (1,2):
            for part in self.case["parts"].values():
                part["shape"] = [n,n,n]
            r = solve(self.case)["fields"]
            extra = r["additional_projections"]["cooler"]
            self.assertAlmostEqual(extra["total_W"],0)
            np.testing.assert_allclose(extra["moment_W_m"],[0,1/600,0],atol=1e-14)
            self.assertGreater(np.ptp(r["temperature_K"]),1)

    def test_transient(self):
        self.t.update(times_s=[0,.1,.2],initial_K=300,capacity_J_m3K=dict(A=1e6,B=2e6))
        self.t["additional_sources"]["cooler"]["power_scale"] = [1,0]
        r = solve(self.case)["fields"]
        self.assertAlmostEqual(r["intervals"][0]["source_J"]["cooler"],-.1)
        self.assertAlmostEqual(r["intervals"][1]["input_J"],0)
        del self.t["additional_sources"]
        r = solve(self.case)["fields"]
        np.testing.assert_allclose(r["temperature_K"],300)
