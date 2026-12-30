import unittest

from benchmarks.panel_lag_grid import compare, emit
from os_physics import solve


class LagGrid(unittest.TestCase):
    def test_lag_and_depth_are_separate(self):
        point = dict(fast_s=.0025, slow_s=.00451, slow_scale=.00451/.0045,
                     sign=-1, rise_K=.2, radius_K=.005)
        # Different path and layer weights. Odd layer count splits cells.
        witness = dict(depth_m=.0025, outer_weight=.2, trials=[point], limit_K=.21)
        data = emit(12, 7, 4, point)
        rows = solve(data)["grid_probes"]
        trial, = compare(witness, 12, 7, 4)["trials"]
        def gain(name):
            return rows[name]["grid_modal"]["windows"][0]["mean_rise_K"]
        expected = 0.
        for name, weight in (("fast", .75), ("slow", .25)):
            value = .8*gain(name+"_inner")+.2*gain(name+"_outer")
            self.assertAlmostEqual(trial[name+"_K"], value, 12)
            expected += weight*value
        self.assertAlmostEqual(trial["rise_K"], expected, 12)
        self.assertEqual(trial["reverses"], expected > .21)
        with self.assertRaises(ValueError):
            compare(witness, 12, 7, 6)

    def test_missing_calibration(self):
        self.assertEqual(compare(dict(unresolved="missing"), 4, 4, 4)["unresolved"], "missing")
