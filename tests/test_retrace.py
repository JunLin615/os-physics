import unittest

import numpy as np

from os_physics import examples, workflow


class Retrace(unittest.TestCase):
    def setUp(self):
        self.flow = examples.load("workflow/tracked_scan")
        self.job = self.flow["inputs"]["assembly"]

    def test_ray_moments(self):
        mount = workflow.solve(**self.flow)["steps"]["mount"]["fields"]
        report = mount["case"]["metadata"]["retrace"]
        self.assertGreater(report["maximum_l1_W"][0], 1e-5)
        self.assertLessEqual(report["maximum_l1_W"][-1], 1e-11)
        for row, weights in zip(report["projections"], [[.1,.3], [.3,.1]]):
            state = mount["result"]["history"][row["stage"]]
            x = np.asarray(state["structure"]["deformed_m"])
            q = np.asarray(mount["case"]["steps"][row["stage"]]["extra_power_W"])
            self.assertAlmostEqual(q.sum(), .4)
            # Both rays have fixed z and y - 0.75 x, regardless of surface motion.
            np.testing.assert_allclose(q @ x[:, 2], .4*.007, atol=1e-13, rtol=0)
            np.testing.assert_allclose(q @ (x[:, 1]-.75*x[:, 0]), np.dot(weights,[.003,.004]),
                                       atol=1e-13, rtol=0)
        self.assertAlmostEqual(mount["result"]["history"][1]["stored_J"], .8)

    def test_shared_heater(self):
        self.job["stages"][1]["heaters"] = [dict(face=["cold","mount"],power_W=.5)]
        mount = workflow.solve(**self.flow)["steps"]["mount"]["fields"]
        self.assertAlmostEqual(mount["result"]["history"][1]["input_J"], 1.8)

    def test_unresolved(self):
        self.job["retrace"]["max_iterations"] = 1
        with self.assertRaisesRegex(ValueError, "unresolved"):
            workflow.solve(**self.flow)

    def test_miss(self):
        self.job["retrace"].update(directions=dict(scan=[-1,0,0]), upstream_m=1e-8)
        with self.assertRaisesRegex(ValueError, "missed"):
            workflow.solve(**self.flow)
