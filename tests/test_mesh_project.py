from copy import deepcopy
import unittest
from unittest.mock import patch

from os_physics import examples, gmsh, project, solve, workflow


class MeshProject(unittest.TestCase):
    def setUp(self):
        self.case = examples.load("mesh_project")

    def test_bar(self):
        original = deepcopy(self.case)
        out = solve(self.case)
        self.assertEqual(original, self.case)
        for layer in out["layers"].values():
            result = layer["fields"]
            self.assertAlmostEqual(result["balance_W"], 0)
            for p, t in zip(layer["case"]["structure"]["nodes_m"], result["temperature_K"]):
                self.assertAlmostEqual(t, 300 + p[0]*1000)
        self.assertAlmostEqual(out["layers"]["fine"]["audit"]["heater"]["common_m2"], 1e-4)
        path = "layers/fine/fields/temperature_K/2"
        record = project.record(self.case, source="synthetic", revision="test",
                                readings={path: dict(unit="K", absolute=1e-10)})
        self.assertTrue(project.replay(record)["within"])

    def test_pressure(self):
        self.case.pop("thermal")
        self.case.update(order=2, pressure_Pa={"heater": 1e5})
        steps = [dict(name="project", case=self.case),
                 dict(name="repeat", case="steps/project/fields/layers/fine/case")]
        out = workflow.solve(source="test", steps=steps)["steps"]
        self.assertEqual(out["repeat"]["fields"], out["project"]["fields"]["layers"]["fine"]["fields"])
        self.assertAlmostEqual(out["repeat"]["fields"]["displacement_m"][2][0], -2e-6, places=12)

    def test_registered(self):
        case = examples.load("analysis/import_solid")
        mesh = case["mesh"]
        layers = {}
        for key in ("initial", "refined"):
            layers[key] = dict(mesh=mesh, regions={"glass": "body"},
                               selections={"clamp": "mount", "loaded face": "heater"})
            mesh = dict(mesh, text=gmsh.refine(**mesh)["text"])
        self.case.update(layers=layers)
        out = solve(self.case)
        self.assertTrue(out["layers"]["refined"]["audit"]["heater"]["within"])
        layers["refined"]["mesh"]["length_m"] = 1
        with self.assertRaisesRegex(ValueError, "refined"):
            solve(self.case)

    def test_reject_before_solve(self):
        edits = [dict(selections={"A": "heater", "B": "mount"}),
                 dict(regions={"plate": "other"}), dict(selections={"A": "mount", "B": "mount"})]
        for edit in edits:
            case = deepcopy(self.case)
            case["layers"]["fine"].update(edit)
            with patch("os_physics.mesh_project.run") as run:
                with self.assertRaisesRegex(ValueError, "fine"):
                    solve(case)
                run.assert_not_called()
        mesh = self.case["layers"]["fine"]["mesh"]
        mesh["faces"]["A"][0][0] = -1
        with self.assertRaisesRegex(ValueError, "connectivity"):
            solve(self.case)
