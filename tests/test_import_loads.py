import json
import unittest

import numpy as np

from benchmarks.import_loads import request
from benchmarks.remesh_pad import case
from os_physics import solve
from os_physics.project import record, replay, run


class ImportedLoads(unittest.TestCase):
    def test_registered_analysis(self):
        for order in (1, 2):
            data = dict(request(), quadratic=order == 2)
            project = record(data, analysis="import_loads", revision="test", source="synthetic",
                             readings={"result/temperature_K/1": dict(unit="K", absolute=1e-12)})
            self.assertTrue(replay(json.loads(json.dumps(project)))["within"])
            fields = project["fields"]
            self.assertTrue(fields["controls"]["mount"]["within"])
            self.assertEqual(fields["result"], solve(fields["case"]))
            direct = solve(case(order=order))
            for key in ("temperature_K", "applied_power_W"):
                np.testing.assert_allclose(fields["result"][key], direct[key], atol=1e-12)
            for key in ("reaction_N", "displacement_m"):
                np.testing.assert_allclose(fields["result"]["structure"][key],
                                           direct["structure"][key], atol=1e-13)

    def test_displaced_mount(self):
        data = request()
        data["rebuilt"]["placement"]["origin_m"][1] += .005
        data["observe"] = "mount"
        with self.assertRaisesRegex(ValueError, "footprint on mount"):
            run(dict(data, require_full=False), "import_loads")

    def test_support_edges(self):
        data = request()
        data["fixed_axes"]["joint"] = [1]
        fields = run(data, "import_loads")
        model = fields["case"]["structure"]
        x = np.asarray(model["nodes_m"])
        self.assertEqual(len(model["midpoint_axes"]), 20)
        for i, j, axis in model["midpoint_axes"]:
            self.assertEqual(x[i, 0], x[j, 0])

    def test_incomplete_load(self):
        data = request()
        data["observe"] = "mount"
        # Remove just one load triangle, keeping the clamp intact.
        text = data["rebuilt"]["text"]
        data["rebuilt"]["text"] = text.replace("4 2 2 2 2 2 8 6\n", "").replace(
            "$Elements\n10", "$Elements\n9")
        with self.assertRaisesRegex(ValueError, "coverage"):
            run(data, "import_loads")
        row = run(dict(data, require_full=False), "import_loads")
        self.assertAlmostEqual(row["coverage"]["joint"]["reference_only_m2"], .00005)
        self.assertFalse(row["coverage"]["joint"]["within"])
