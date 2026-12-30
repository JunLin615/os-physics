import unittest

from benchmarks.tank_frozen import check, replay
from benchmarks.tank_scale import case
from os_physics.tank_scale import solve


class Frozen(unittest.TestCase):
    def test_reuse_all_intervals(self):
        data = case()
        fitted = solve(**data, return_log_parameters=True)
        repeated = replay(data, fitted["log_parameters"])
        for key in ("fluid_K", "wall_K", "probe_K"):
            self.assertEqual(repeated[key], fitted["holdout"][key])
        for key, values in repeated["heat"].items():
            self.assertEqual(values, fitted["holdout"]["heat"][key])
        self.assertNotIn("log_parameters", solve(**data))

    def test_freeze_needs_same_inputs(self):
        data = case()
        with self.assertRaisesRegex(ValueError, "identical"):
            check(data, {"case": {}})
        with self.assertRaises(ValueError):
            solve(**data, return_log_parameters=1)
        with self.assertRaises(ValueError):
            replay(data, [0]*6)
