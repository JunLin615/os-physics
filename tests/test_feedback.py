import json
from pathlib import Path
from unittest import TestCase
from os_physics.feedback import iterate


def linear_optics(requests):
    rows = []
    for request in requests:
        ray = request["rays"][0]
        point = ray["point_m"]
        power = request["stack"]["layers"][0]["n"][1]
        heat = dict(frame="bench",source="synthetic",points_m=[point],power_W=[power],total_W=power)
        band = dict(incident_W=1,reflected_W=1-power,transmitted_W=0,absorbed_W=power,uncovered_W=0)
        result = dict(heat=heat,centroid_m=point,balance_error_W=0,bands=dict(test=band))
        rows.append(dict(input=request,result=result))
    return rows


class Feedback(TestCase):
    def setUp(self):
        root = Path(__file__).parents[1]
        self.case = json.loads((root/"examples/assembly.json").read_text())
        self.beam = dict(task="beam",rays=[dict(point_m=[0,0,0],power_W=1)],
                         stack=dict(layers=[dict(n=[2,.3])]))
        self.law = dict(source="synthetic",dn_per_K=[0],dk_per_K=[.001],range_K=[295,375])

    def test_linear(self):
        out = iterate(self.case,self.beam,linear_optics,**self.law)
        # P = .3 + .001 * 60 P
        self.assertAlmostEqual(out["absorption"]["total_W"],.3/.94)
        self.assertAlmostEqual(out["surface"]["temperature_K"][0],300+18/.94)

    def test_unresolved(self):
        with self.assertRaises(RuntimeError):
            iterate(self.case,self.beam,linear_optics,max_iterations=1,**self.law)
        self.law["range_K"] = [295,310]
        with self.assertRaisesRegex(ValueError,"range"):
            iterate(self.case,self.beam,linear_optics,**self.law)
