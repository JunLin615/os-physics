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

    def test_perpendicular_patches(self):
        self.case["triangles"] = [[0,2,1], [0,1,3]]
        self.beam["rays"] *= 2
        settings = dict(self.law, target_normals=[[0,0,-1],[0,-1,0]],
                        incident_directions=[[0,0,1],[.8,.6,0]], max_angle_deg=.01)
        out = iterate(self.case, self.beam, linear_optics, **settings)
        self.assertEqual(out["assembly"]["projection"]["triangle_indices"], [0,1])
        self.assertEqual(out["surface"]["triangle_indices"], [0,1])
        self.assertAlmostEqual(out["surface"]["local_angle_deg"][1], 53.130102354)
        settings["incident_directions"][0][2] = -1
        with self.assertRaisesRegex(ValueError, "front-facing"):
            iterate(self.case, self.beam, linear_optics, **settings)

    def test_wrong_incident(self):
        self.beam["rays"][0]["power_W"] = .5
        with self.assertRaisesRegex(ValueError, "incident"):
            iterate(self.case, self.beam, linear_optics, **self.law)
