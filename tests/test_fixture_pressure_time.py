import unittest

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
