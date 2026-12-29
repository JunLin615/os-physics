import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from os_physics.project import record, replay_analyses


class Archive(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.names = ("thermal_slopes", "temperature_duration")
        mock = patch("os_physics.project.analyses", return_value=dict.fromkeys(self.names))
        mock.start()
        self.addCleanup(mock.stop)
        for name in self.names:
            case = json.loads((Path(__file__).parents[1]/"studies"/(name+".json")).read_text())
            project = record(case, analysis=name, revision="first", source="synthetic",
                             readings={"threshold_K": dict(absolute=0, unit="K")})
            (self.root/(name+".json")).write_text(json.dumps(project))
        self.path = self.root/"thermal_slopes.json"

    def test_full_fields(self):
        self.assertTrue(replay_analyses(self.root)["complete"])
        data = json.loads(self.path.read_text())
        data["fields"]["panels"] += 1
        self.path.write_text(json.dumps(data))
        report = replay_analyses(self.root)
        self.assertFalse(report["complete"])
        row = report["results"]["thermal_slopes"]
        self.assertTrue(row["within"])
        self.assertFalse(row["fields_equal"])

    def test_provenance_and_partial(self):
        data = json.loads(self.path.read_text())
        self.path.write_text(json.dumps(dict(data, revision="second")))
        report = replay_analyses(self.root)
        self.assertEqual(report["revisions"], ["first", "second"])
        self.assertFalse(report["complete"])
        self.path.write_text(json.dumps(dict(data, analysis="another")))
        report = replay_analyses(self.root)
        self.assertIn("unresolved", report["results"]["thermal_slopes"])
        self.assertTrue(report["results"]["temperature_duration"]["within"])
        self.path.rename(self.root/"renamed.json")
        report = replay_analyses(self.root)
        self.assertEqual(report["unexpected"], ["renamed"])
        self.assertEqual(report["missing"], ["thermal_slopes"])
        self.assertFalse(report["complete"])
