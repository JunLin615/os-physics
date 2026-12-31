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

    def test_local_absorption(self):
        mount = examples.solve("workflow/absorbing_scan")["steps"]["mount"]["fields"]
        meta = mount["case"]["metadata"]
        report = meta["beams"]["scan"]
        np.testing.assert_allclose(report["reference_J"], [.4, .8, 0])
        for projection in meta["retrace"]["projections"]:
            i = projection["stage"]
            hits = projection["hits"]
            state = mount["result"]["history"][i]
            absorbed = sum(h["reference_W"]*(1+.02*(h["temperature_K"]-300)) for h in hits)
            self.assertAlmostEqual(absorbed+sum(h["outgoing_W"] for h in hits), 1.)
            self.assertAlmostEqual(state["stored_J"], (1+i)*absorbed, places=10)
            self.assertAlmostEqual(report["absorbed_J"][i], state["stored_J"], places=10)
            self.assertGreater(absorbed, .4)

    def test_invalid_law(self):
        law = dict(source="synthetic", temperature_K=[290, 320], relative_absorption=[3, 3])
        self.job["retrace"]["absorption"] = dict(scan=law)
        with self.assertRaisesRegex(ValueError, "exceeds incident"):
            workflow.solve(**self.flow)
        law.update(temperature_K=[200, 250])
        with self.assertRaisesRegex(ValueError, "outside absorption"):
            workflow.solve(**self.flow)
