import unittest

from os_physics import examples, project


class Frontier(unittest.TestCase):
    def test_bracket(self):
        result = examples.solve("analysis/bracket_frontier")
        self.assertEqual(result["frontier"],["4mm","5mm","6mm"])
        self.assertEqual(result["designs"]["3mm"]["cases"]["heavy"]["violations"],["stress"])

    def test_conductor(self):
        job = dict(base=examples.load("thermal"),designs=dict(
            base={},better={"links/0/2":6},same={"links/0/2":6},bad={"links/0/2":-1}),
            scenarios=dict(light={},heavy={"power_W/0":12}),
            metrics=dict(cold=dict(path="fields/temperature_K/0",unit="K",goal="min"),
                         link=dict(path="inputs/links/0/2",unit="W/K",goal="max")))
        result = project.run(job,"frontier")
        self.assertEqual(result["frontier"],["better","same"])
        self.assertEqual(result["designs"]["base"]["dominated_by"],["better","same"])
        self.assertEqual(result["designs"]["bad"]["status"],"unresolved")
        self.assertAlmostEqual(result["designs"]["better"]["worst"]["cold"]["value"],310)
        job["scenarios"]["light"]["links/0"] = [0,1,4]
        with self.assertRaisesRegex(ValueError,"overlap"):
            project.run(job,"frontier")

    def test_select_record(self):
        job = examples.load("analysis/bracket_frontier")
        job["select"] = ["4mm","heavy"]
        key = "fields/summary/peak_final_K"
        data = project.record(job,analysis="frontier",source="synthetic",revision="local",
                              readings={key:dict(absolute=1e-9,unit="K")})
        result = data["fields"]
        self.assertEqual(result["inputs"]["layers"][0]["thickness_m"],.004)
        self.assertEqual(result["inputs"]["ports"]["payload"]["force_N"][2],-10)
        self.assertTrue(project.replay(data)["within"])
        self.assertEqual(project.run(result["inputs"]),result["fields"])

    def test_mesh_disagreement(self):
        job = dict(base=examples.load("thermal"), designs={"default":{}}, scenarios={"on":{}},
                   meshes={"a":{}, "b":{"links/1/2":1}},
                   ranges={"power_W/0":[3,6,2],"links/0/2":[3,6,3]},
                   metrics={"peak":dict(path="fields/temperature_K/0",unit="K",goal="min",max=307)})
        result = project.run(job,"frontier")
        row = result["designs"]["default"]
        self.assertTrue(row["mesh_disagreement"])
        self.assertEqual(row["status"], "unresolved")
        self.assertEqual(result["frontier"],[])
        worst = row["worst"]["peak"]
        self.assertEqual(worst["select"],["default","on","b",0,1])
        direct = project.run(dict(job,select=worst["select"]),"frontier")
        self.assertAlmostEqual(direct["fields"]["temperature_K"][0],308)
        self.assertEqual(direct["parameters"],{"links/0/2":3,"power_W/0":6})
        job["ranges"]["links/0/2"] = [-3,3,3]
        job["metrics"]["peak"]["max"] = 305
        row = project.run(job,"frontier")["designs"]["default"]
        self.assertEqual(row["status"],"violated")
        self.assertTrue(row["incomplete"])
        self.assertIn("error", row["cases"]["on"]["samples"][0])
        self.assertAlmostEqual(row["observed_worst"]["peak"]["value"],308)
