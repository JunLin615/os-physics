import json
import math
from pathlib import Path
import unittest
import numpy as np

from os_physics import solve
from os_physics._monitor_settle import _partition


class Settling(unittest.TestCase):
    def example(self, name="settling"):
        return json.loads(
            (
                Path(__file__).resolve().parents[1] / "examples" / (name + ".json")
            ).read_text()
        )

    def test_hidden_peak(self):
        result = solve(self.example())
        self.assertEqual(result["settled_sample_s"], 0)
        row = result["continuous"]
        np.testing.assert_allclose(row["coefficients_rad"], [0.001, -0.001], atol=1e-15)
        lo, hi = row["settling_bracket_s"]
        exact = -math.log((1 - math.sqrt(0.6)) / 2)
        self.assertTrue(lo < exact < hi and hi - lo < 1.01e-6)
        self.assertGreater(row["witness"]["deviation_rad"], 0.0001)
        self.assertEqual(
            [r["state"] for r in row["intervals"]],
            ["within", "unresolved", "outside", "unresolved", "within"],
        )

    def test_tail_after_window(self):
        case = self.example("monitor_post")
        case["network"]["times_s"] = [0, 1]
        result = solve(dict(case, settling_resolution_s=1e-5))
        self.assertIsNone(result["settled_sample_s"])
        lo, hi = result["continuous"]["settling_bracket_s"]
        self.assertTrue(lo < math.log(250) / 0.4 < hi)

    def test_cancellation(self):
        case = self.example()
        case["network"].update(
            links=[], convection=[[0, 1, 300], [1, 1, 300]], power_W=[1, 1, 0]
        )
        self.assertEqual(solve(case)["continuous"]["settling_bracket_s"], [0, 0])
        with self.assertRaises(ArithmeticError):
            _partition(np.array([1.0]), np.array([1.0]), 0.1, 0.01, work=1)

    def test_nonuniform_capacity(self):
        case = self.example()
        case["network"].update(
            capacity_J_K=[2.0, 3.0, 0.0],
            links=[[0, 1, 0.3], [1, 2, 2.0]],
            times_s=[0, 0.1, 1, 3, 5],
        )
        report = solve(case)
        row = report["continuous"]
        for t, y in zip(case["network"]["times_s"], report["history"]):
            error = np.exp(-t * np.array(row["rates_per_s"])) @ row["coefficients_rad"]
            self.assertAlmostEqual(
                y["pointing_rad"] - report["steady_rad"], error, delta=1e-14
            )

    def test_limits(self):
        for opts in [
            dict(settling_limit_rad=None),
            dict(settling_resolution_s=0),
            dict(settling_limit_rad=0),
        ]:
            with self.assertRaises(ValueError):
                solve(dict(self.example(), **opts))
