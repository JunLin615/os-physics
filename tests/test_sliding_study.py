import copy
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.project import run
from os_physics.sliding_study import compare


class SlidingStudy(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/sliding_passive.json").read_text())

    def test_unchanged_linear_motion(self):
        for key in ("thermal_closure_m_K", "passive_tolerance_K", "network", "contact_W_K", "feedback_iterations"):
            del self.case[key]
        self.case["closure_m"][-1] = [-1e-6, 1e-6]
        result = run(dict(case=self.case, subdivisions=3), "sliding_refinement")
        self.assertNotIn("peak_abs_delta_K", result)
        self.assertAlmostEqual(result["delta_dissipation_J"], 0)
        for row in result["changes"]:
            self.assertTrue(row["same_sequence"])
            np.testing.assert_allclose(row["delta_event_s"], [0], atol=1e-14)
            self.assertAlmostEqual(row["delta_duration_s"], 0)

    def test_scheduled_heat(self):
        self.case["network"]["extra_power_W"] = [[.001*i,0,0,0,0] for i in range(3)]
        original = copy.deepcopy(self.case)
        result = compare(self.case)
        self.assertEqual(self.case, original)
        self.assertEqual(len(result["delta_temperature_K"]), 4)
        self.assertGreater(result["peak_abs_delta_K"], 0)
        for mode in ("coarse","fine"):
            self.assertAlmostEqual(result[mode]["energy"]["external_heat_J"], .0345)

    def test_missed_engagement(self):
        self.case["closure_m"] = [[1e-6, -7.8e-7]]*4
        result = compare(self.case)
        self.assertFalse(result["changes"][1]["same_sequence"])
        self.assertIsNone(result["changes"][1]["delta_event_s"])

    def test_invalid(self):
        for value in (0, 1., True):
            with self.assertRaises(ValueError):
                compare(self.case, value)
        with self.assertRaisesRegex(ValueError, "iteration_limit"):
            compare(dict(self.case, feedback_iterations=1))
