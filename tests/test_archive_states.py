import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from os_physics.field_changes import compare
from os_physics.project import replay_analyses


class States(unittest.TestCase):
    def test_crossings_including_zero(self):
        row, = compare([1e-22, 0., 5, -2, 2., -0.], [-1e-22, 1., 6, 0, 2, 0.])
        self.assertEqual([v["path"] for v in row["sign_changes"]], [[0], [1], [3]])
        self.assertEqual([v["path"] for v in row["integer_changes"]], [[2], [3]])
        self.assertEqual(row["count"], 4)

    def test_bool_is_a_state_even_if_numeric_reading_matches(self):
        data = dict(format="os-physics/project-2", analysis="fixture", revision="a",
                    environment={}, case={}, fields=dict(force_N=1, active=[True]),
                    readings=dict(force_N=dict(unit="N", absolute=0)))
        with TemporaryDirectory() as root, patch("os_physics.project.analyses",
                return_value={"fixture": None}), patch("os_physics.project.run",
                return_value=dict(force_N=1., active=[1])):
            (Path(root)/"fixture.json").write_text(json.dumps(data))
            for flag in (False, True):
                report = replay_analyses(root, field_changes=flag)
                row = report["results"]["fixture"]
                self.assertTrue(row["within"])
                self.assertFalse(row["fields_equal"])
                self.assertFalse(report["complete"])
            self.assertEqual(row["changes"][0]["kind"], "type")
