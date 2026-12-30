from copy import deepcopy
import unittest

from benchmarks.tank_trace import trace, contrast
from benchmarks.tank_scale import case
from os_physics.tank_scale import solve


class Trace(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = trace(case())

    def test_repeated_parameters_and_step(self):
        first = self.data
        row = first["evaluations"][0]
        self.assertEqual(len(row["residual"]), 64)
        self.assertEqual(len(row["jacobian"]), len(row["residual"]))
        self.assertEqual(len(row["jacobian"][0]), len(first["parameter_order"]))
        other = deepcopy(first)
        other["evaluations"][0]["jacobian"][1][1] += 1.
        other["evaluations"][1]["log_parameters"][1] += 1.
        report = contrast(first, other)
        self.assertTrue(report["first_change"]["identical_parameters"])
        self.assertEqual(report["first_step_change"]["index"], 1)
        self.assertEqual(report["shared_parameter_prefix"], 1)

    def test_shorter_and_default(self):
        first = self.data
        other = deepcopy(first)
        other["evaluations"].pop()
        self.assertTrue(contrast(first, other)["first_change"]["missing_evaluation"])
        self.assertIsNone(contrast(first, first)["first_change"])
        self.assertNotIn("fit_trace", solve(**first["case"]))
        with self.assertRaises(ValueError):
            solve(**first["case"], return_fit_trace=1)
