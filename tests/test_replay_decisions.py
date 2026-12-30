import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from benchmarks.replay_decisions import audit


class Decisions(unittest.TestCase):
    def test_order_and_threshold(self):
        with TemporaryDirectory() as root, patch("benchmarks.replay_decisions.run",
                return_value=dict(energy=[1, 2], residual=-1e-22)):
            data = dict(analysis="fixture", format="os-physics/project-2", revision="test",
                        case={}, fields=dict(energy=[1, 1], residual=1e-22))
            (Path(root)/"fixture.json").write_text(json.dumps(data))
            rules = [dict(left="energy/0", right="energy/1", unit="J"),
                     dict(left="residual", right=0, unit="J"),
                     dict(left="energy/1", right=0, unit="J")]
            result = audit(Path(root), {"fixture": rules})
            self.assertFalse(result["relations_unchanged"])
            rows = result["results"]["fixture"]["comparisons"]
            self.assertEqual([r["changed"] for r in rows], [True, True, False])
            self.assertEqual(rows[0]["stored"]["relation"], "=")
            self.assertEqual(rows[0]["current"]["relation"], "<")
            self.assertTrue(audit(Path(root), {"fixture": rules[2:]})["relations_unchanged"])

    def test_unresolved(self):
        with TemporaryDirectory() as root, patch("benchmarks.replay_decisions.run",
                return_value=dict(a=True)):
            data = dict(analysis="fixture", format="os-physics/project-2", revision="test",
                        case={}, fields=dict(a=1))
            (Path(root)/"fixture.json").write_text(json.dumps(data))
            rules = [dict(left="a", right=0, unit="1"), dict(left="b", right=1, unit="K")]
            result = audit(Path(root), {"fixture": rules, "missing": rules})
            self.assertFalse(result["relations_unchanged"])
            self.assertIn("unresolved", result["results"]["missing"])
            for row in result["results"]["fixture"]["comparisons"]:
                self.assertIn("unresolved", row)
