import json
import math
from pathlib import Path
import unittest
from os_physics import solve


class Shutters(unittest.TestCase):
    def setUp(self):
        path = (
            Path(__file__).resolve().parents[1] / "examples" / "detector_settling.json"
        )
        self.case = json.loads(path.read_text())

    def test_translation(self):
        result = solve(self.case)["continuous"]
        self.assertEqual(result["settling_bracket_s"], [0.0, 0.0])
        data = result["detectors"]
        initial = -2e-5 * (1 - math.exp(-0.3)) * (1 - math.exp(-0.1)) / 0.1
        self.assertAlmostEqual(sum(data["common_far_rad"]), 0.0, delta=1e-16)
        self.assertAlmostEqual(sum(data["mismatch_rad"]), initial, delta=1e-16)
        a, b = data["settling_bracket_s"]
        self.assertTrue(a < math.log(-initial / 1e-6) < b)

    def test_simultaneous(self):
        for side in self.case["detector_windows"].values():
            side.update(delay_s=0.0, width_s=0.0)
        self.case["network"]["power_W"][1] = 2.0
        result = solve(self.case)["continuous"]
        self.assertEqual(
            result["detectors"]["settling_bracket_s"], result["settling_bracket_s"]
        )
        self.assertEqual(result["detectors"]["mismatch_rad"], [0.0, 0.0])

    def test_direct_reads(self):
        self.case["network"].update(power_W=[0.5, 1.0, 0], times_s=[0, 0.3])
        for side in self.case["detector_windows"].values():
            side.update(width_s=0.0)
        data = solve(self.case)
        a, b = [t["structure"]["displacement_m_rad"] for t in data["history"]]
        measured = (a[1][1] - b[2][1]) / 0.1
        deviation = math.fsum(data["continuous"]["detectors"]["coefficients_rad"])
        self.assertAlmostEqual(measured - data["steady_rad"], deviation, delta=1e-14)

    def test_validation(self):
        for opts in [dict(settling_resolution_s=None), dict(detector_windows={})]:
            with self.assertRaises(ValueError):
                solve(dict(self.case, **opts))
        self.case["detector_windows"]["near"]["width_s"] = -0.1
        with self.assertRaises(ValueError):
            solve(self.case)
