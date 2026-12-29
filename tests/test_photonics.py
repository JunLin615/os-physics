import json
from pathlib import Path
from unittest import TestCase
from os_physics import solve
from os_physics.photonics import with_beam


class Exchange(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/assembly.json").read_text())
        band = dict(incident_W=2, reflected_W=.25, transmitted_W=.75, absorbed_W=1, uncovered_W=0)
        self.beam = dict(input=dict(task="beam"), result=dict(heat=self.case["absorption"],
                         centroid_m=[.00075,0,0], bands=dict(test=band), balance_error_W=0))

    def test_import(self):
        out = solve(with_beam(self.case, self.beam))
        self.assertAlmostEqual(out["temperature_K"][1],405)
        self.assertAlmostEqual(out["projection"]["mapped_W"],1)
        self.assertNotIn("metadata", self.case)

    def test_mismatch(self):
        for key,value in (("centroid_m",[0,0,0]),("balance_error_W",.001),("heat",None)):
            bad = dict(self.beam, result=dict(self.beam["result"], **{key:value}))
            with self.assertRaises(ValueError):
                with_beam(self.case,bad)
