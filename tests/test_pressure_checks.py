import json
import unittest

import numpy as np

from benchmarks.replay_gap import coupon
from benchmarks.stop_patch import case
from os_physics import solve
from os_physics.project import record, replay


class PressureChecks(unittest.TestCase):
    def test_prescribed_tilt(self):
        data = case()["model"]
        data["pressure_checks"] = {"shoe": dict(depth=1)}
        row = solve(data)["anchors"]["shoe"]["pressure_check"]
        np.testing.assert_allclose(row["compression_N"], 625., rtol=1.e-14)
        expected = [.02, .01*5/6, .005]
        np.testing.assert_allclose(row["centroid_m"], np.repeat(expected, 2).reshape(3, 2))

    def test_replay_and_error(self):
        model = coupon()
        base = solve(model)
        self.assertNotIn("pressure_check", base["anchors"]["right"])
        model["pressure_checks"] = {"right": dict(depth=2, gap_error_m=1.e-9)}
        trial = solve(model)
        self.assertEqual(base["fields"], trial["fields"])
        bounds = trial["anchors"]["right"]["pressure_check"]["compression_N"]
        force = -base["anchors"]["right"]["stop_resultant"]["normal_force_N"]
        np.testing.assert_allclose(np.subtract(bounds, force), [-.5, .5], atol=1.e-9)
        data = record(model, source="synthetic stop", revision="test",
                      readings={"anchors/right/pressure_check/compression_N/0":
                                dict(unit="N", absolute=0.)})
        saved = json.loads(json.dumps(data))
        self.assertTrue(replay(saved)["within"])
        self.assertEqual(saved["fields"], json.loads(json.dumps(solve(saved["case"]))))

    def test_open_and_invalid(self):
        model = coupon()
        model["anchors"]["right"]["stop"]["gap_m"] = 3.e-6
        model["pressure_checks"] = {"right": dict(depth=0)}
        row = solve(model)["anchors"]["right"]["pressure_check"]
        self.assertIsNone(row["centroid_m"])
        self.assertEqual(row["compression_N"], [0., 0.])
        for spec in ([], {"left": {}}, {"right": {"depth": True}},
                     {"right": {"node_error_m": -1, "depth": 1}}, {"right": {"degree": 3}}):
            with self.assertRaisesRegex(ValueError, "pressure|unilateral"):
                solve(dict(model, pressure_checks=spec))
