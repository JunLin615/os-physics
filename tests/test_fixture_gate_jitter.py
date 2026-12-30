import json
import unittest

from benchmarks.fixture_gate_loss import _jitter
from test_fixture_pulse_exposure import trace


class Jitter(unittest.TestCase):
    def test_linear_worst_corner_and_inconclusive_center(self):
        zero = trace([0, 4], 0, 0, 0)
        changes = [(zero, trace([0, 4], -1.5, 1, 0))]*4
        def trial(m):
            r = _jitter(changes, (0, 2, .5, 1.5), [.25, .25], m, 32)
            json.dumps(r, allow_nan=False)
            return {tuple(v["signs"]): v for v in r["patterns"]}
        r = trial(.25)
        self.assertEqual(r[1, 1, 1, 1]["status"], "witnessed")
        # Latest center 1.75, width 1.25, worst start 1.5 and width 1.
        self.assertEqual(r[1, 1, 1, 1]["worst"][0]["margin_nrad"], [.5, .5])
        self.assertEqual(r[1, -1, 1, -1]["status"], "excluded")
        self.assertEqual(trial(.5)[1, 1, 1, 1]["status"], "unresolved")
        with self.assertRaises(ValueError):
            _jitter(changes, (0, 2, .5, 1.5), [.25, .5], 0, 32)
