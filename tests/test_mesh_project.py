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

    def test_split_and_volume(self):
        layer = self.case["layers"]["fine"]
        faces = layer["mesh"]["faces"]
        faces["other"] = faces["B"][1:]
        faces["B"] = faces["B"][:1]
        layer["selections"]["other"] = "heater"
        layer["merge_faces"] = True
        expected = dict(body=dict(centroid_m=[.01,.005,.005], volume_m3=2e-6))
        self.case.update(expected_regions=expected, check_volume=True)
        row = solve(self.case)["layers"]["fine"]
        self.assertAlmostEqual(row["region_audit"]["body"]["common_m3"], 2e-6, places=15)
        self.assertAlmostEqual(max(row["fields"]["temperature_K"]), 320)
        expected["body"]["volume_m3"] *= 1e9
        with self.assertRaisesRegex(ValueError, "scale"):
            solve(self.case)

    def test_hidden_volume_change(self):
        layer = self.case["layers"]["fine"]
        mesh = layer["mesh"]
        # Remove an element touching neither tagged end face.
        faces = [set(t) for group in mesh["faces"].values() for t in group]
        i = next(i for i, cell in enumerate(mesh["tetrahedra"])
                 if not any(face <= set(cell) for face in faces))
        mesh["tetrahedra"].pop(i)
        mesh["cell_regions"].pop(i)
        with patch("os_physics.mesh_project.run", return_value={}) as run:
            solve(self.case)
            run.reset_mock()
            with self.assertRaisesRegex(ValueError, "volume coverage"):
                solve(dict(self.case, check_volume=True))
            run.assert_not_called()

    def test_named_drive(self):
        self.case["materials"]["alloy"]["rho_kg_m3"] = 2500
        self.case.update(free_modes=2, dynamic=dict(
            times_s=[0, 1e-5, 2e-5], pressure_Pa=dict(heater=[0, 1000, 0]),
            support_groups=["mount"], mass_per_s=0, stiffness_s=0))
        out = solve(self.case)
        for row in out["layers"].values():
            job = row["dynamic"]
            self.assertEqual(job["analysis"], "base_history")
            self.assertAlmostEqual(job["loads"]["resultant_N"][1][0], -.1)
            self.assertAlmostEqual(job["fields"]["mass_kg"], .005)
            for a,b in zip(row["unloaded"]["fields"]["frequency_Hz"],
                           job["fields"]["frequency_Hz"]):
                self.assertAlmostEqual(a, b, places=6)
            self.assertGreater(job["fields"]["strain_J"][-1], 0)
            self.assertEqual(job["fields"], project.run(job["case"], job["analysis"]))

    def test_harmonic(self):
        self.case["materials"]["alloy"]["rho_kg_m3"] = 2500
        self.case.update(dynamic=dict(drive_Hz=[1, 100], counts=[2],
            pressure_imag_Pa=dict(heater=1000), mass_per_s=1, stiffness_s=0))
        for row in solve(self.case)["layers"].values():
            job = row["dynamic"]
            self.assertEqual(job["analysis"], "base_sweep")
            self.assertAlmostEqual(job["loads"]["resultant_imag_N"][0], -.1)

    def test_base_only(self):
        self.case["materials"]["alloy"]["rho_kg_m3"] = 2500
        self.case.update(dynamic=dict(times_s=[0, 1e-5], mass_per_s=1, stiffness_s=0,
            observe_groups=["heater"], stress_regions=["body"], base_m_s2=[[0,0,0],[1,0,0]]))
        for row in solve(self.case)["layers"].values():
            job = row["dynamic"]
            self.assertEqual(job["analysis"], "sparse_history")
            self.assertEqual(job["fields"]["observe"], row["selections"]["heater"]["nodes"])
            self.assertEqual(len(job["case"]["stress_cells"]), len(job["case"]["structure"]["tetrahedra"]))

    def test_axial_step_before_reflection(self):
        from os_physics.holdout import asynchronous

        self.case["materials"]["alloy"]["rho_kg_m3"] = 2500
        self.case.update(dynamic=dict(times_s=[0,1e-5,2e-5,3e-5], mass_per_s=0,
            stiffness_s=0, pressure_Pa={"heater":[1000]*4}), gauges=dict(end=dict(
                field="relative_m", selection="heater", axis=[1,0,0])))
        # Zero Poisson ratio. Uniform step traction gives u = -pt / sqrt(rho E).
        speed = -1000/(2500*1e9)**.5
        meter = dict(channel="end", unit="m", readings=[
            [1e-5, 1e-5, speed*1e-5], [1e-5, 3e-5, speed*2e-5],
            [2e-5, 2e-5, None], [3e-5, 4e-5, 0]])
        errors = {}
        for key, row in solve(self.case)["layers"].items():
            score = asynchronous(row["gauges"], {"ref":meter})["ref"]
            self.assertEqual(score["paired"], 2)
            self.assertEqual([r["status"] for r in score["rows"][2:]], ["missing","outside"])
            errors[key] = score["rmse"]
        self.assertLess(errors["fine"], errors["base"])
        self.assertLess(errors["fine"], 2e-10)
        self.case["dynamic"]["observe_groups"] = ["mount"]
        with self.assertRaisesRegex(ValueError, "include heater"):
            solve(self.case)
        self.case["dynamic"]["observe_groups"] = ["heater"]
        for row in solve(self.case)["layers"].values():
            self.assertLess(row["gauges"]["end"]["values"][1], 0)
