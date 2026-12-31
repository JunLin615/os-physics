import tempfile
import unittest
from pathlib import Path

import numpy as np
from benchmarks.mesh_edits import job
from os_physics import mesh_edits, project, segment_store


class Edits(unittest.TestCase):
    def test_resume(self):
        case = mesh_edits.compile_history(**job())
        result = project.run(case, "partition_history")
        self.assertAlmostEqual(result["totals"]["removed_J"], .5)
        self.assertAlmostEqual(result["totals"]["after_J"], 1.5)
        with tempfile.TemporaryDirectory() as root:
            path = Path(root)/"bar.db"
            segment_store.create(path, case, analysis="partition_history", source="test", revision="a")
            start = segment_store.advance(path, revision="a", budget=1)
            self.assertFalse(start["complete"])
            segment_store.advance(path, revision="a", checkpoint=start["checkpoint"])
            self.assertTrue(segment_store.advance(path, revision="a", replay=True)["complete"])
            for i, row in enumerate(result["history"]):
                stored = segment_store.sample(path, i)["result"]["history"][0]
                self.assertEqual(row, stored)
                change = row["registration"]["changes"]["body"]
                for key in ("added_m3", "removed_m3", "retained_m3"):
                    self.assertAlmostEqual(change[key], row["totals"][key], places=16)

    def test_identity(self):
        for field in ("scale", "retained", "frame", "unit"):
            j = job()
            step = j["layers"][1]
            mesh = step["layer"]["mesh"]
            if field == "scale":
                mesh["nodes_m"] = (1000*np.array(mesh["nodes_m"])).tolist()
            elif field == "frame":
                mesh["frame"] = "table"
            elif field == "retained":
                step["retained_m3"]["body"] = 0.
            else:
                mesh["nodes_mm"] = mesh.pop("nodes_m")
            with self.assertRaises((TypeError, ValueError)):
                mesh_edits.compile_history(**j)

    def test_force(self):
        j = job()
        j["force_N"] = {"heater": [-2, 0, 0]}
        with self.assertRaises(ValueError):
            mesh_edits.compile_history(**j)
        j["layers"].pop(1)
        j["layers"][1]["retained_m3"]["body"] = 2e-6
        j["layers"][1]["layer"] = job()["layers"][1]["layer"]
        for p in j["layers"][1]["layer"]["mesh"]["nodes_m"]:
            p[0] *= 2
        case = mesh_edits.compile_history(**j)
        np.testing.assert_allclose(np.sum(case["edits"][1]["advance"]["loads_N"], axis=0), [-2,0,0])
        self.assertAlmostEqual(project.run(case,"partition_history")["totals"]["after_J"], 2.)
