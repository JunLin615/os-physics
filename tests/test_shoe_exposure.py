import unittest

from benchmarks.shoe_exposure import request
from os_physics import solve


class Exposure(unittest.TestCase):
    def test_partition(self):
        case = request()
        sensors = case["thermal"]["stop_windows"]
        for name, span in (("a", [.25,.5]), ("b", [.5,.75])):
            sensors[name] = dict(sensors["center"], window_s=span)
        result = solve(case)
        readings = result["fields"]["stop_windows"]
        r = readings["center"]
        self.assertAlmostEqual(r["mean_duration_s"], .22287743, places=7)
        self.assertAlmostEqual(r["mean_duration_s"], sum(readings[k]["mean_duration_s"]
                                                        for k in ("a","b")))
        self.assertNotIn("snapshots", result["fields"])
        model = result["case"]
        model["snapshot_indices"] = [0]
        model["stop_feedback"]["initial_Pa"] = 1e6
        again = solve(model)["stop_windows"]["center"]
        self.assertAlmostEqual(again["mean_duration_s"], r["mean_duration_s"], places=8)

    def test_misregistration(self):
        case = request()
        sensor = case["thermal"]["stop_windows"]["center"]
        sensor["frame"] = "elsewhere"
        with self.assertRaisesRegex(ValueError, "frame"):
            solve(case)
        sensor["frame"] = "bench"
        for p in sensor["nodes_m"]:
            p[1] += .0051
        with self.assertRaisesRegex(ValueError, "coverage"):
            solve(case)

    def test_restart(self):
        from os_physics.stop_starts import compare

        model = solve(request())["case"]
        controls = dict(initial_Pa=[0., 1e6], restart=dict(depth=1, spread_K=1e-6, spread_N=1e-4),
                        halvings=1, limits=dict(mean_duration_s=.001))
        report = compare(model, **controls)
        self.assertFalse(report["within_changes"])
        coarse, fine = report["levels"]
        self.assertAlmostEqual(coarse["stop_windows"]["center"]["mean_duration_s"], .22287743)
        delta = report["changes"][0]
        self.assertEqual(delta["unmet"], ["mean_duration_s"])
        self.assertEqual(delta["mean_duration_s"]["window"], "center")
        self.assertAlmostEqual(delta["mean_duration_s"]["shifts_s"]["center"],
                               fine["stop_windows"]["center"]["mean_duration_s"]-.22287743)
        model["stop_feedback"]["max_iterations"] = 1
        failed = compare(model, **controls)
        self.assertEqual(failed["changes"][0]["unmet"], ["incomplete"])
        self.assertNotIn("stop_windows", failed["levels"][0])
