import unittest
import numpy as np

from os_physics import examples, solve, solid_pulse


class Joint(unittest.TestCase):
    def test_series(self):
        j = examples.load("mesh_joint")
        h = j["history"]
        # Four 10 K drops across baths, two cubes plus 10 K across joint.
        h["baths"] = dict(mount=dict(K=350,W_m2K=1000), heater=dict(K=300,W_m2K=1000))
        h["initial_K"] = dict(body=[340,330]*4,tip=[320]*4+[310]*4)
        j["segments"] = [dict(dt_s=.1)]
        r = solve(j)
        step = r["response"]["steps"][0]
        np.testing.assert_allclose(step["temperature_K"], [340,330]*4+[320]*4+[310]*4,atol=1e-10,rtol=0)
        self.assertAlmostEqual(sum(f["left_to_right_J"] for f in step["interfaces"]),.1)
        self.assertAlmostEqual(sum(step["trace_rejected_J"][8:]),.1)
        np.testing.assert_allclose(step["relative_m"],r["equilibrium"]["displacement_m"],atol=1e-17)

    def test_budget(self):
        j = examples.load("mesh_joint")
        j.update(viscous_s=dict(alloy=1e-6))
        r = solve(j)
        for step in r["response"]["steps"]:
            Q = sum(f["left_to_right_J"] for f in step["interfaces"])
            self.assertAlmostEqual(sum(step["trace_stored_J"][:8])+Q,
                                   sum(step["deposited_J"][:8]), places=11)
            self.assertAlmostEqual(sum(step["trace_stored_J"][8:])-Q,
                                   step["input_J"]+sum(step["deposited_J"][8:]),places=11)
        self.assertGreater(step["damping_J"],0)
        self.assertEqual(step["input_J"],2e-6)
        pulse = dict(r["pulse"])
        a,b = pulse.pop("segments")
        start = solid_pulse.solve(**pulse,segments=[a])
        pulse.pop("initial")
        end = solid_pulse.solve(**pulse,segments=[b], restart=start["restart"])
        self.assertEqual(step,end["steps"][0])
        sparse = solve(dict(j,sparse_modes=2))["response"]["steps"][1]
        for key in ("temperature_K","absolute_accel_m_s2","stress_Pa"):
            np.testing.assert_allclose(step[key],sparse[key],atol=1e-6)

    def test_insulation(self):
        j = examples.load("mesh_joint")
        j["history"]["interfaces"][0]["W_m2K"] = 0
        first = solve(j)["response"]["steps"][0]
        np.testing.assert_allclose(first["temperature_K"],[310]*8+[300]*8)
        j["history"]["interfaces"] = []
        with self.assertRaisesRegex(ValueError,"declare every interface"):
            solve(j)
