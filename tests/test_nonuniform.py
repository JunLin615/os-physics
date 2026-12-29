import json
import subprocess
import sys
import unittest

from benchmarks.nonuniform import heater, measure
from os_physics import solve


class NonuniformHeat(unittest.TestCase):
    def test_space(self):
        runs = [measure(n, 1, "exponential") for n in (4, 8, 16)]
        for run in runs:
            self.assertLess(run["time_max_K"], 1e-9)
            self.assertAlmostEqual(run["stored_J"], 8.)
        for coarse, fine in zip(runs, runs[1:]):
            ratio = coarse["combined_max_K"] / fine["combined_max_K"]
            self.assertTrue(3.5 < ratio < 4.1, ratio)

    def test_time_and_cancellation(self):
        runs = [measure(8, steps) for steps in (32, 64, 128)]
        for coarse, fine in zip(runs, runs[1:]):
            ratio = coarse["time_max_K"] / fine["time_max_K"]
            self.assertTrue(1.95 < ratio < 2.01, ratio)
        self.assertLess(runs[1]["combined_max_K"], .0001)
        self.assertGreater(runs[2]["combined_max_K"], .01)

    def test_cli(self):
        case = heater(4, 4)
        expected = solve(case)
        run = subprocess.run([sys.executable, "-m", "os_physics", "-"],
                             text=True, input=json.dumps(case), capture_output=True, check=True)
        self.assertEqual(json.loads(run.stdout), expected)
        self.assertAlmostEqual(sum(expected["power_W"]), 4.)
        self.assertAlmostEqual(sum(expected["temperature_K"]) / 32, 310.)
