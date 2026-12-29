import json
from pathlib import Path
from unittest import TestCase
from os_physics import solve
from os_physics.monitor import locate


class Monitor(TestCase):
    def test_warmup(self):
        case = json.loads((Path(__file__).parents[1]/"examples/monitor_post.json").read_text())
        result = solve(case)
        # Difference mode has C = 1 J/K, G = 0.4 W/K. Exact backward Euler.
        self.assertAlmostEqual(result["steady_rad"], .0025)
        self.assertAlmostEqual(result["pointing_rad"], .0025*(1-1.1**-80))
        self.assertEqual(result["settled_sample_s"], 14.5)
        self.assertAlmostEqual(result["history"][-1]["internal_y_m"], 0)
        case["network"]["power_W"] = [.5, .5, 0]
        self.assertAlmostEqual(solve(case)["pointing_rad"], 0)

    def test_regenerated(self):
        nodes = [[1,0],[0,0]]
        self.assertEqual(locate(nodes, [0,0], 0), 1)
        for point in ([.5,0], [3,0]):
            with self.assertRaises(ValueError):
                locate(nodes, point, .6)
