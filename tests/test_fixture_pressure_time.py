import unittest

from benchmarks.fixture_pressure_crossing import crossing
from benchmarks.fixture_pressure_time import split


def report(n, full, half):
    def trace(m, value):
        return [dict(time_s=i*(6.e-6/m), tilt_nrad=value, tilt_rate_nrad_s=0.)
                for i in range(m+1)]
    return dict(substeps=n, depth=2, alpha_per_s=1., beta_s=.1,
                rows=[dict(thermal_layers=i+1, traces=dict(full=trace(2*n, i*full),
                                                           mechanical_x2=trace(4*n, i*half)))
                      for i in range(2)])


class PressureTime(unittest.TestCase):
    def test_difference_of_layer_differences(self):
        a, b = report(1, -4., 2.), report(2, 1., 3.)
        clock = [1e-7, 2e-7, 1e-6, 2e-6]
        result = split(a, b, clock, 1.)
        for key, value in (("dynamics", 6), ("temperature_history", -1), ("joint", 5)):
            self.assertEqual(result[key]["envelope"]["minimum_nrad"], [value]*2)
        self.assertIsNone(result["temperature_history"]["sign"])
        b["rows"][0]["traces"]["full"][1]["time_s"] += 1e-7
        with self.assertRaisesRegex(ValueError, "clock"):
            split(a, b, clock)
        b["alpha_per_s"] = 0.
        with self.assertRaisesRegex(ValueError, "double"):
            split(a, b, clock)
        b["unresolved"] = "history"
        self.assertEqual(split(a, b, clock)["unresolved"], [None, "history"])

    def test_matched_crossings(self):
        a, b = report(1, -4., 2.), report(2, 1., 3.)
        self.assertIn("unresolved", crossing(a, b))
        for r, key, start in ((a, "mechanical_x2", 1.1e-6), (b, "full", .9e-6)):
            for point in r["rows"][1]["traces"][key]:
                point.update(tilt_nrad=start-point["time_s"], tilt_rate_nrad_s=-1.)
        out = crossing(a, b, jitter=1.e-8)
        self.assertNotIn("unresolved", out)
        self.assertEqual(out["effects"]["replay"]["sign"], 1)
        self.assertEqual(out["effects"]["live"]["sign"], -1)
        lo, hi = out["replay_minus_live_s"]
        self.assertLess(lo, 2.e-7)
        self.assertGreater(hi, 2.e-7)
        self.assertEqual(out["center_source"], "midpoint")
        fixed = crossing(a, b, trigger=1.e-7)
        self.assertEqual(fixed["center_source"], "specified")
        self.assertEqual(fixed["center_s"], 1.e-7)
        self.assertIn("unresolved", fixed)
        self.assertEqual(fixed["effects"]["live"]["sign"], 1)
        self.assertEqual(fixed["effects"]["replay"]["sign"], 1)
        with self.assertRaises(ValueError):
            crossing(a, b, trigger=float("nan"))
        self.assertIn("unresolved", crossing(a, b, jitter=1.e-7))
        self.assertIn("unresolved", crossing(a, b, margin=1.))
        with self.assertRaises(ValueError):
            crossing(a, b, jitter=-1.)
