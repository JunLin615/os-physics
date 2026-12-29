from unittest import TestCase
from pathlib import Path
import json
from os_physics import solve


class Joint(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/joint.json").read_text())

    def test_closure(self):
        result = solve(self.case)
        state = result["structure"]["history"][0]
        self.assertAlmostEqual(state["contacts"][0]["normal_N"],2)
        self.assertAlmostEqual(state["displacement_m_rad"][1][0],2e-6, places=13)
        self.assertAlmostEqual(result["thermal"]["temperature_K"][0],302)
        self.assertLess(result["mismatch_K"],1e-8)

    def test_gap(self):
        self.case["structure"]["contacts"][0]["gap_m"] = 20e-6
        self.assertAlmostEqual(solve(self.case)["thermal"]["temperature_K"][0],306)
        with self.assertRaisesRegex(RuntimeError, "mismatch"):
            solve(dict(self.case, max_iterations=1))
