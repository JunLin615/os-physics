import json
from math import exp
from pathlib import Path
from unittest import TestCase

import numpy as np
from os_physics import solve


class AssemblyPulse(TestCase):
    def setUp(self):
        path = Path(__file__).parents[1]/"examples/assembly-pulse.json"
        self.case = json.loads(path.read_text())

    def test_backward_euler_and_pose(self):
        # Each node has C=1/6000 J/K and each branch G=1/60 W/K.
        # At dt=C/G the error relative to steady state halves per step.
        r = solve(self.case)
        np.testing.assert_allclose(r["capacity_J_K"], np.full(4, 1/6000))
        np.testing.assert_allclose(np.array(r["history_K"])[:, 1], [300, 322.5, 311.25])
        first, second = r["intervals"]
        self.assertAlmostEqual(first["input_J"], .01)
        self.assertAlmostEqual(first["sink_J"], .00625)
        self.assertAlmostEqual(second["stored_J"], -.001875)
        self.assertLess(max(abs(row["imbalance_J"]) for row in r["intervals"]), 1e-14)
        self.assertAlmostEqual(r["sink_W"][0], .1875)
        self.assertAlmostEqual(r["balance_W"], 0)
        poses = r["pose_history"]
        self.assertEqual(poses[-1]["pose"], r["pose"])
        # Thermal strain uses the mean rise of 22.5/4 at the first step.
        # The observed centroid is 1/3 mm along x and y.
        np.testing.assert_allclose(poses[1]["pose"]["translation_m"], [3.75e-8]*2+[0], atol=1e-15)

    def test_refine_to_exponential(self):
        def error(n):
            r = solve(dict(self.case, times_s=np.linspace(0, .01, n+1).tolist(),
                           power_scale=None, pose_indices=[]))
            return abs(r["temperature_K"][1] - (300 + 45*(1-exp(-1))))
        self.assertLess(error(80), .52*error(40))
        self.assertLess(error(80), .11)

    def test_insulated(self):
        r = solve(dict(self.case, fixed_K={}))
        self.assertAlmostEqual(sum(row["stored_J"] for row in r["intervals"]), .01)
        self.assertEqual(r["sink_W"], [0]*4)

    def test_bad_schedule(self):
        for change in (dict(initial_K=[290]*4), dict(times_s=[0, 1, 1]),
                       dict(power_scale=[1, -1]), dict(capacity_J_m3K=[0]),
                       dict(pose_indices=[3]), dict(times_s=None)):
            with self.subTest(change=change), self.assertRaises(ValueError):
                solve(dict(self.case, **change))
