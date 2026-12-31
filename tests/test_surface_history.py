import unittest

import numpy as np

from os_physics import examples, solve, workflow


class SurfaceHistory(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.steps = examples.solve("workflow/scan")["steps"]

    def test_reconstruction(self):
        series = self.steps["series"]["fields"]["samples"]
        self.assertEqual(series[-1]["temperature_K"], self.steps["surface"]["fields"]["temperature_K"])
        self.assertEqual([s["time_s"] for s in series], [0,.01,.03,.04])
        for sample in series:
            self.assertEqual(sample["uncovered_indices"], [4])
            self.assertIn("cell_samples", sample)
            pose = sample["pose"]
            points = np.array(sample["projected_m"]) + pose["residual_m"]
            for transform in [pose["relative"], pose["datum"]]:
                points = points @ np.transpose(transform["rotation"]) + transform["translation_m"]
            np.testing.assert_allclose(points, sample["deformed_m"], rtol=0, atol=2e-17)

    def test_dynamic_datum(self):
        base = self.steps["series"]["case"]
        row = base["snapshots"][0]
        state = dict(row["structure"], displacement_m=[[.001,0,0]]*4)
        sample = solve(dict(base, snapshots=[dict(row, structure=state)]))["samples"][0]
        np.testing.assert_allclose(sample["pose"]["relative"]["translation_m"], 0, atol=1e-17)
        np.testing.assert_allclose(sample["pose"]["translation_m"], [.001,0,0], atol=1e-17)

    def test_quadratic_subselection(self):
        flow = examples.load("workflow/scan")
        mesh = flow["inputs"]["part"]
        del mesh["free_modes"]
        mesh["order"] = 2
        flow["steps"][2]["case"]["case"]["snapshot_indices"] = [2, 0]
        flow["steps"].pop(3)
        samples = workflow.solve(**flow)["steps"]["series"]["fields"]["samples"]
        self.assertEqual([s["time_s"] for s in samples], [.03,0])
        self.assertEqual(samples[0]["displacement_order"], 2)
        self.assertGreater(samples[0]["pose"]["sag_pv_m"], 0)

    def test_mismatch(self):
        base = self.steps["series"]["case"]
        row = base["snapshots"][0]
        for changes in [dict(time_s=.1),dict(structure=dict(row["structure"],frame="elsewhere"))]:
            with self.assertRaisesRegex(ValueError, "snapshot"):
                solve(dict(base, snapshots=[dict(row, **changes)]))
