import unittest

from benchmarks.fixture_gate_loss import _jitter
from test_fixture_pulse_exposure import trace


class CornerScreen(unittest.TestCase):
    def test_translated_duration_and_exclusion(self):
        zero = trace([0, 1.25, 4], 0, 0, 0)
        changes = [(zero, trace([0, 1.25, 4], -1.5, 1, 0))]*2
        def trial(m):
            r = _jitter(changes, (0, 2, .5, 1.5), [.25, .25], m, 32, True)
            return next(v for v in r["patterns"] if v["signs"] == (1, 1))
        r = trial(.25)
        self.assertEqual(r["status"], "witnessed")
        self.assertEqual(r["best_margin_nrad"], [.5, .5])
        self.assertEqual(r["changes_nrad"], [[.875]*2]*2)
        self.assertEqual(trial(.5)["status"], "excluded")
