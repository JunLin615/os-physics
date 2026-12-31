import unittest

import numpy as np

from os_physics import bench


class Target(unittest.TestCase):
    def test_independent(self):
        case = bench.example()
        result = bench.solve(**dict(case, max_extensions=0))
        np.testing.assert_allclose(result["targets"]["cool"]["temperature_K"], 300)
        self.assertLess(abs(result["targets"]["warm"]["balance_W"]), 1e-9)
        self.assertGreater(result["phases"]["warm"]["samples"][-1]["max_error_K"], .1)
        self.assertEqual(result["phases"]["cool"]["status"], "unresolved")

    def test_dropout(self):
        case = dict(bench.example(False, 2000), max_extensions=1, missing_s=[601])
        result = bench.solve(**case)
        self.assertEqual(result["extensions"], 1)
        self.assertEqual(result["phases"]["cool"]["missed_s"], [601])
        self.assertIsNone(result["phases"]["cool"]["elapsed_s"])
        self.assertEqual(case["assembly"]["thermal"]["times_s"][-1], 601)

    def test_trigger(self):
        from os_physics import examples
        case = examples.load("analysis/recovery_pulse")
        blocked = bench.solve(**dict(case, max_extensions=0))
        self.assertEqual(blocked["trigger"]["status"], "withheld")
        self.assertNotIn("vibration", blocked["mount"])
        row = bench.solve(**case)
        self.assertEqual(row["trigger"]["time_s"], row["end_s"])
        self.assertEqual(row["mount"]["vibration"]["stage"], len(row["samples"])-1)
        readings = row["trigger"]["detector"]["samples"]
        np.testing.assert_allclose(readings[0]["reading_rad"], row["samples"][-1]["reading_rad"])
        self.assertEqual(readings[-1]["time_s"], 4e-6)
