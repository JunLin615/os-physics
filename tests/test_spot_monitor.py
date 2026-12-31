import unittest

import numpy as np

from os_physics import examples, solve


class SpotMonitor(unittest.TestCase):
    def setUp(self):
        self.case = examples.load("spot_monitor")
        self.spot = self.case["spot"]

    def test_clipping(self):
        result = solve(self.case)
        row = result["samples"][1]
        self.assertEqual(row["near"]["captured_W"], .004)
        far = row["far"]
        self.assertEqual(far["rays"][0]["status"], "miss")
        self.assertEqual(far["captured_W"]+far["missed_W"], far["incident_W"])
        self.assertEqual(far["current_A"], .0015)
        # Remaining rays see material coordinates -2 and +2 mm, weighted 2:1.
        np.testing.assert_allclose(row["reading_rad"], [-np.arctan(1/150),0], atol=1e-15)
        self.assertEqual(result["summary"]["outside_indices"], [1])
        self.assertEqual(result["summary"]["partial_indices"], [1])
        self.assertEqual(result["summary"]["settled_sample_s"], 2)

    def test_weak_and_missed(self):
        self.spot["far"]["minimum_A"] = .0016
        self.case["criteria"]["limit_rad"] = .01
        result = solve(self.case)
        row = result["samples"][1]
        self.assertEqual(row["far"]["status"], "weak")
        self.assertIsNone(row["reading_rad"])
        self.assertEqual(result["summary"]["missed_indices"], [1])
        self.assertEqual(result["summary"]["settled_sample_s"], 2)
        self.case["snapshots"][1]["structure"]["displacement_m"][:3] = [[0,.03,0]]*3
        row = solve(self.case)["samples"][1]
        self.assertEqual(row["near"]["status"], "miss")
        self.assertIsNone(row["near"]["uv_m"])
        self.assertEqual(row["far"]["current_A"], .0015)

    def test_piecewise_response(self):
        self.case["nodes_m"].append([.1,0,-.01])
        self.case["far"] = [[3,6,5],[6,4,5]]
        for row in self.case["snapshots"]:
            d = row["structure"]["displacement_m"]
            d.append(d[-1])
        self.spot.update(offsets_m=[[-.004,0],[.004,0]], power_W=[.002,.002])
        self.spot["far"] = dict(responsivity_A_W=[.75,.25])
        ref = solve(self.case)["reference"]["far"]
        self.assertAlmostEqual(ref["optical_uv_m"][0], 0)
        self.assertAlmostEqual(ref["uv_m"][0], -.002)
        self.assertAlmostEqual(ref["current_A"], .002)

    def test_zero_and_invalid(self):
        for key,value in [("power_W",[0,1,2]), ("offsets_m",[[0,0]]),
                          ("near",dict(responsivity_A_W=[1,2])),
                          ("far",dict(responsivity_A_W=0))]:
            with self.assertRaises(ValueError):
                solve(dict(self.case, spot=dict(self.spot, **{key:value})))

    def test_contact(self):
        case = examples.solve("workflow/contact_scan")["steps"]["detector"]["case"]
        original = solve(case)["samples"]
        self.spot.update(offsets_m=[[0,0]], power_W=[.004])
        for row, baseline in zip(solve(dict(case, spot=self.spot))["samples"], original):
            for field in ("reading_rad", "rigid_reading_rad", "shape_contribution_rad"):
                np.testing.assert_allclose(row[field], baseline[field], atol=1e-15)
