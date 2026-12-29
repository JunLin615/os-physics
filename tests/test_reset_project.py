import json
import unittest
from pathlib import Path

from os_physics.project import record, replay, run


class ResetStudy(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1]/"studies"/"probe_resets.json"
        self.data = json.loads(path.read_text())

    def test_whole_pair(self):
        r = run(self.data, "probe_resets")
        self.assertEqual(r["retained_pairs"], [4])
        self.assertEqual(r["covered_pairs"], [1])
        self.assertEqual(r["branches"][1]["covered"], [[True, False]])
        self.assertEqual(r["branches"][2]["bounded_indices"], [2])
        self.assertEqual(r["branches"][2]["anchored"], [True, False])

    def test_prediction_only(self):
        self.data.pop("measured_difference_K")
        result = run(self.data, "probe_resets")
        self.assertNotIn("covered_pairs", result)
        self.assertEqual(result["retained_pairs"], [4])

    def test_record(self):
        data = record(self.data, source="synthetic", revision="test", analysis="probe_resets",
                      readings={"covered_pairs/0": dict(unit="1", absolute=0)})
        self.assertTrue(replay(json.loads(json.dumps(data)))["within"])
