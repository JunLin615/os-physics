import unittest

import numpy as np

from os_physics import examples, solve


class RayMonitor(unittest.TestCase):
    def setUp(self):
        self.case = examples.load("ray_monitor")
        self.state = self.case["snapshots"][1]["structure"]

    def last(self):
        return solve(self.case)["samples"][1]

    def test_translations(self):
        np.testing.assert_allclose(self.last()["reading_rad"], np.arctan([-1e-4,2e-4]))
        self.state["displacement_m"] = [[.02,.001,.002]]*6
        np.testing.assert_allclose(self.last()["reading_rad"], 0, atol=1e-15)

    def test_rotation(self):
        # In material coordinates the ray makes exactly the inverse rotation.
        a = .03
        c,s = np.cos(a),np.sin(a)
        x = np.array(self.case["nodes_m"])
        self.state["displacement_m"] = (x @ [[c,s,0],[-s,c,0],[0,0,1]]-x).tolist()
        np.testing.assert_allclose(self.last()["reading_rad"], [-a,0], atol=1e-15)

    def test_miss(self):
        self.state["displacement_m"][3:] = [[0,.02,0]]*3
        row = self.last()
        self.assertIsNone(row["reading_rad"])
        self.assertEqual(row["far"]["status"], "miss")
        self.assertEqual(row["near"]["status"], "hit")

    def test_vibration(self):
        steps = examples.solve("workflow/vibration_monitor")["steps"]
        result = steps["detector"]["fields"]
        self.assertTrue(result["base_relative"])
        row = result["samples"][8]
        self.assertAlmostEqual(row["reading_rad"][1], 8.0041086e-7, places=13)
        self.assertEqual(row["time_s"], .016)
        job = steps["detector"]["case"]
        job["base_response"]["observe"] = [1,0,2,3,4]
        with self.assertRaisesRegex(ValueError, "mesh order"):
            solve(job)

    def test_scan(self):
        steps = examples.solve("workflow/scan_monitor")["steps"]
        row = steps["detector"]["fields"]["samples"][-1]
        # Moving origin node by -d on each axis leaves the opposite face fixed.
        d = -steps["coupon"]["fields"]["fields"]["structure"]["displacement_m"][0][0]
        np.testing.assert_allclose(row["reading_rad"], -np.arctan(d/(.01+2*d)), rtol=1e-8)

    def test_checks(self):
        for key, value in [("frame","other"),("mid_edges",[[0,1]])]:
            with self.assertRaisesRegex(ValueError, "linear"):
                self.state[key] = value
                self.last()
            self.state.pop(key)
            self.state["frame"] = "bench"

    def test_separate_meshes(self):
        case = self.case
        nodes = case.pop("nodes_m")
        states = case.pop("snapshots")
        for name, start in (("near", 0), ("far", 3)):
            history = []
            for snap in states:
                d = snap["structure"]["displacement_m"][start:start+3]
                history.append(dict(index=snap["index"], time_s=snap["time_s"],
                                    displacement_m=d, rotation=np.eye(3).tolist(),
                                    translation_m=d[0]))
            case[name] = dict(frame="bench", points_m=nodes[start:start+3],
                              triangles=[[0,1,2]], history=history)
        row = self.last()
        np.testing.assert_allclose(row["rigid_reading_rad"], np.arctan([-1e-4,2e-4]))
        np.testing.assert_allclose(row["shape_contribution_rad"], 0, atol=1e-15)
        case["far"]["history"][0]["time_s"] = 1
        with self.assertRaisesRegex(ValueError, "time_s"):
            self.last()

    def test_contact_monitor(self):
        rows = examples.solve("workflow/contact_monitor")["steps"]["detector"]["fields"]["samples"]
        self.assertEqual([r["time_s"] for r in rows], [1,3,10])
        row = rows[1]
        self.assertGreater(abs(row["shape_contribution_rad"][0]), 8e-6)
        np.testing.assert_allclose(np.array(row["shape_contribution_rad"])+row["rigid_reading_rad"],
                                   row["reading_rad"])

    def test_sampled_recovery(self):
        self.case["criteria"] = dict(limit_rad=1e-5, dwell_s=1.)
        snaps = self.case["snapshots"]
        snaps.append(dict(snaps[0], time_s=3., index=2))
        self.assertIsNone(solve(self.case)["summary"]["settled_sample_s"])
        snaps.insert(0, dict(snaps[0], time_s=4., index=3))
        report = solve(self.case)["summary"]
        self.assertEqual(report["settled_sample_s"], 3.)
        self.assertEqual(report["sampled_peak_s"], 1.)
        self.assertEqual(report["outside_indices"], [1])
        self.state["displacement_m"][3:] = [[0,.02,0]]*3
        report = solve(self.case)["summary"]
        self.assertEqual(report["missed_indices"], [1])
        self.assertEqual(report["detected_count"], 3)
        self.assertEqual(report["settled_sample_s"], 3.)

    def test_no_detection(self):
        self.case["snapshots"] = self.case["snapshots"][1:]
        self.state["displacement_m"][3:] = [[0,.02,0]]*3
        report = solve(self.case)["summary"]
        self.assertIsNone(report["sampled_peak_rad"])
        self.assertIsNone(report["settled_sample_s"])

    def test_design_study(self):
        rows = examples.solve("workflow/scan_design")["steps"]["compare"]["fields"]["rows"]
        self.assertTrue(all(s["values"]["detected"] == 3 for s in rows))
        self.assertLess(rows[1]["delta"]["tension_N"], 0)
        self.assertEqual(rows[0]["values"]["settled_sample_s"], 10.)
        self.assertIsNone(rows[2]["values"]["settled_sample_s"])
