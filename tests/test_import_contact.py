import unittest

import numpy as np

from benchmarks.import_pads import request
from os_physics import solve
from os_physics.project import run


class ImportContact(unittest.TestCase):
    def test_pair(self):
        data = run(request(), "import_contact")
        case, result = data["case"], data["result"]
        self.assertEqual(result, solve(case))
        self.assertEqual(case["metadata"]["bodies"]["cold"]["node_offset"], 8)
        self.assertEqual(len(result["sample_m"]), 12)
        step = result["history"][0]
        self.assertAlmostEqual(sum(step["heat_out_W"]), 1)
        transfer = step["resultants"][0]["transfer"]
        np.testing.assert_allclose(transfer["a"]["force_N"], [-10,0,0], atol=1e-10)
        np.testing.assert_allclose(transfer["b"]["moment_Nm"], [0,.05,-.05], atol=1e-11)
        np.testing.assert_allclose(transfer["balance_Nm"], 0, atol=1e-12)

    def test_shift(self):
        data = request()
        data["bodies"]["cold"]["mesh"]["placement"]["origin_m"][1] += .004
        with self.assertRaisesRegex(ValueError, "coverage"):
            run(data, "import_contact")
        data["pairs"][0]["overlap_m2"] = 6e-5
        result = run(data, "import_contact")["result"]
        self.assertAlmostEqual(result["overlap"]["0"]["uncovered_b_m2"], 4e-5)
        self.assertAlmostEqual(result["history"][0]["balance_W"], 0)

    def test_reject(self):
        data = request()
        data["pairs"][0]["a"][0] = "cold"
        with self.assertRaisesRegex(ValueError, "distinct bodies"):
            run(data, "import_contact")
        data = request()
        data["bodies"]["hot"]["fixed_axes"]["mount"] = [3]
        with self.assertRaisesRegex(ValueError, "fixed axes"):
            run(data, "import_contact")

    def test_imposed_clamp(self):
        from os_physics.examples import solve as example
        data = example("analysis/import_contact")
        self.assertEqual(solve(data["case"]), data["result"])
        clamp, slide, release = data["result"]["history"]
        # Two cubes and a contact spring each have 10 MN/m stiffness.
        np.testing.assert_allclose(data["reactions"][0]["hot"]["force_N"], [10,0,0], atol=1e-10)
        np.testing.assert_allclose(clamp["resultants"][0]["mean_relative_m"],
                                   [1e-6,0,0], atol=1e-15)
        self.assertEqual(set(slide["state"]), {"slip"})
        self.assertEqual(set(release["state"]), {"open"})
        for row in data["reactions"]:
            for key in ("force_N", "moment_Nm"):
                np.testing.assert_allclose(np.add(row["hot"][key], row["cold"][key]), 0, atol=1e-9)

    def test_distributed_and_locked_loads(self):
        job = request()
        job["stages"] = [dict(loads=[dict(face=["hot", "joint"], force_N=[2,0,0]),
                                     dict(face=["cold", "mount"], force_N=[0,3,0])]), {}]
        data = run(job, "import_contact")
        first, last = data["reactions"]
        np.testing.assert_allclose(np.add(first["hot"]["force_N"], first["cold"]["force_N"]),
                                   [-2,-3,0], atol=1e-10)
        np.testing.assert_allclose(np.add(first["hot"]["moment_Nm"], first["cold"]["moment_Nm"]),
                                   [.015,-.01,-.05], atol=1e-10)
        np.testing.assert_allclose(last["hot"]["force_N"], [10,0,0], atol=1e-10)

    def test_invalid_motion(self):
        move = dict(face=["cold","mount"], translation_m=[1e-6,0,0])
        with self.assertRaisesRegex(ValueError, "conflicting"):
            run(dict(request(), stages=[dict(moves=[move, dict(move, translation_m=[0,0,0])])]),
                "import_contact")
        case = run(request(), "import_contact")["case"]
        for ids in ([[0,1],[0,1]], [[3,1]]):
            with self.assertRaisesRegex(ValueError, "fixed DOFs"):
                solve(dict(case, steps=[dict(prescribed_m=ids)]))
