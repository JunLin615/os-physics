import json
from pathlib import Path
import unittest

from os_physics.project import record, replay, run


class PanelRecord(unittest.TestCase):
    def test_replay_holdout(self):
        fixture = Path(__file__).resolve().parents[1]/"studies"/"panel_partition.json"
        case = json.loads(fixture.read_text())
        project = record(case, source="synthetic", revision="test", analysis="panel_partition",
                         readings={"predictions_K/mid/0": dict(absolute=0, unit="K")})
        fields = project["fields"]
        self.assertNotIn("mid", fields["observed"])
        a, b = fields["fractions"]["bead"]
        self.assertLess(a, .10)
        self.assertGreater(b, .10)
        self.assertLess(b-a, .005)
        self.assertTrue(replay(json.loads(json.dumps(project)))["within"])
        case["observations_K"]["mid"] = [.4, .5]
        self.assertFalse(run(case, "panel_partition")["feasible"])
