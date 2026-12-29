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
