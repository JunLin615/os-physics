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
