import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

from os_physics.field_changes import compare
from os_physics.project import record, replay_analyses


class Changes(unittest.TestCase):
    def test_two_scales(self):
        a = {"readings": [{"m": 100.}, {"m": 1e-20}]}
        b = {"readings": [{"m": 101.}, {"m": -1e-20}]}
        row, = compare(a, b)
        self.assertEqual(row["count"], 2)
        self.assertEqual(row["pattern"], ["readings", None, "m"])
        self.assertEqual(row["absolute"]["path"], ["readings", 0, "m"])
        self.assertEqual(row["scaled"]["path"], ["readings", 1, "m"])
        self.assertEqual(row["scaled"]["magnitude"], 2.)

    def test_structure_and_range(self):
        x = sys.float_info.max
        rows = compare({"a": [True, "left", x], "gone": None},
                       {"a": [1, "right", -x, 0], "new": []})
        self.assertEqual([r["kind"] for r in rows],
                         ["length", "type", "value", "number", "key", "key"])
        self.assertIsNone(rows[3]["absolute"]["magnitude"])
        self.assertEqual(rows[3]["scaled"]["magnitude"], 2.)
        json.dumps(rows, allow_nan=False)

    def test_diagnostics_keep_original_decision(self):
        name = "thermal_slopes"
        case = json.loads((Path(__file__).parents[1]/"studies/thermal_slopes.json").read_text())
        data = record(case, analysis=name, revision="test", source="synthetic",
                      readings={"threshold_K": dict(absolute=0, unit="K")})
        data["fields"]["panels"] += 1
        with tempfile.TemporaryDirectory() as root, patch(
                "os_physics.project.analyses", return_value={name: None}):
            (Path(root)/(name+".json")).write_text(json.dumps(data))
            report = replay_analyses(root, field_changes=True)
            self.assertFalse(report["complete"])
            row, = report["results"][name].pop("changes")
            self.assertEqual(row["pattern"], ["panels"])
            self.assertEqual(report, replay_analyses(root))
