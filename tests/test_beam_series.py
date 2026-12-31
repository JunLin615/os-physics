import copy
import unittest

import numpy as np

from os_physics import examples, workflow
from os_physics.photonics import beam_series


class Scan(unittest.TestCase):
    def test_receivers(self):
        flow = examples.load("workflow/scan")
        before = copy.deepcopy(flow)
        steps = workflow.solve(**flow)["steps"]
        self.assertEqual(flow, before)
        for key in ("grid", "coupon"):
            data = steps[key]["fields"]
            np.testing.assert_allclose(data["absorbed_J"], [.004, .008, 0])
            for j, interval in enumerate(data["fields"]["intervals"]):
                self.assertAlmostEqual(interval["input_J"], data["absorbed_J"][j])
                self.assertLess(abs(interval["imbalance_J"]), 1e-12)
        grid = steps["grid"]["fields"]
        rise = grid["rise_K"]
        self.assertGreater(rise[1][1], rise[1][0])
        self.assertGreater(rise[2][0], rise[2][1])
        coupon = steps["coupon"]["fields"]
        np.testing.assert_allclose(coupon["mappings"]["right"]["nodal_power_W"], [.37,.03,0,0])
        self.assertEqual(len(coupon["fields"]["snapshots"]), 4)
        surface = steps["surface"]["fields"]
        self.assertEqual(surface["uncovered_indices"], [4])
        self.assertLess(surface["displacement_m"][0][2], 0)
        self.assertAlmostEqual(surface["temperature_K"][3], 300 + np.dot(
            coupon["rise_K"][-1][:2], [.9,.1]))

    def test_dark_and_repeat(self):
        job = examples.load("analysis/beam_series")
        job["schedule"] = [None, "right", "right"]
        data = beam_series(**job)
        np.testing.assert_allclose(data["rise_K"][1], 0, atol=1e-12)
        self.assertAlmostEqual(data["total_absorbed_J"], .012)

    def test_invalid(self):
        job = examples.load("analysis/beam_series")
        for bad in [["right"], ["a", "right", None]]:
            with self.assertRaisesRegex(ValueError, "schedule"):
                beam_series(**dict(job, schedule=bad))
        job["calculations"]["left"]["result"]["bands"]["green"]["uncovered_W"] = .1
        with self.assertRaisesRegex(ValueError, "optical band"):
            beam_series(**job)

    def test_uncovered_mesh(self):
        flow = examples.load("workflow/scan")
        flow["inputs"]["part"]["mesh"]["length_m"] = .00005
        with self.assertRaisesRegex(ValueError, "uncovered power"):
            workflow.solve(**flow)

    def test_no_radiation(self):
        job = examples.load("analysis/beam_series")
        faces = job["case"]["grid"]["faces"]
        del faces["z-"]
        bare = beam_series(**job)
        faces["z-"] = {"h_W_m2K": 1000, "ambient_K": 300}
        cooled = beam_series(**job)
        self.assertGreater(bare["rise_K"][-1][0], cooled["rise_K"][-1][0])
