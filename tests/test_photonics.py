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

    def test_balanced_but_wrong_band_or_location(self):
        rows = self.case["absorption"]
        rays = [dict(point_m=x, power_W=1, band=name)
                for x, name in zip(rows["points_m"], ("a","b"))]
        self.beam["input"]["rays"] = rays
        self.beam["result"]["bands"] = {
            r["band"]: dict(incident_W=1, absorbed_W=w, reflected_W=0, transmitted_W=1-w,
                            uncovered_W=0) for r,w in zip(rays, rows["power_W"])}
        out = with_beam(self.case, self.beam)
        self.assertEqual(out["metadata"]["optical_audit"]["max_position_error_m"], 0.)
        rays[0]["band"], rays[1]["band"] = "b", "a"
        with self.assertRaisesRegex(ValueError, "absorbed watts"):
            with_beam(self.case, self.beam)
        rays[0]["point_m"] = [.001,0,0]
        with self.assertRaisesRegex(ValueError, "locations"):
            with_beam(self.case, self.beam)

    def test_legacy_scope_and_vector_shape(self):
        out = with_beam(self.case, self.beam)
        self.assertEqual(out["metadata"]["optical_audit"]["scope"], "aggregate")
        self.beam["result"]["heat"]["power_W"] = [[.25], [.75]]
        with self.assertRaisesRegex(ValueError, "point powers"):
            with_beam(self.case, self.beam)
