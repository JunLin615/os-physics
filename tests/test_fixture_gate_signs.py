import unittest

from benchmarks.fixture_gate_signs import patterns, study
from test_fixture_pulse_exposure import trace


class GateSigns(unittest.TestCase):
    def test_interior_only_and_omitted_signs(self):
        zero = trace([0, 3], 0, 0, 0)
        pairs = [(zero, trace([0, 3], a, b, 0)) for a, b in ((-1.5, 1), (2., -1), (1., 0))]
        def table(budget):
            return {tuple(r["signs"]): r for r in patterns(pairs, 0, 2, .5, 1, budget=budget)["patterns"]}
        self.assertEqual(table(0)[1, 1, 1]["status"], "unresolved")
        result = table(64)
        self.assertEqual(result[1, 1, 1]["status"], "witnessed")
        self.assertEqual(result[-1, -1, 1]["status"], "excluded")
        self.assertEqual(result[1, 1, -1]["status"], "excluded")
        self.assertTrue(all(x[0] > 0 for x in result[1, 1, 1]["changes_nrad"]))

    def test_inconsistent_shared_resolution_and_zero(self):
        flat = trace([0, 3], 0, 0, 0)
        history = {k: flat for k in ("base", "space", "time", "both")}
        a = dict(angle_traces=history, rows=history, substeps=1, axis="mechanical_layers")
        b = dict(a, substeps=2)
        r = study(a, b, 0, 2, .5, 1)
        self.assertTrue(all(row["status"] == "excluded" for row in r["patterns"]))
        b["angle_traces"] = dict(history, base=trace([0, 3], 1, 0, 0))
        with self.assertRaises(ValueError):
            study(a, b, 0, 2, .5, 1)
        self.assertIn("unresolved", study(a, dict(b, unresolved="solver"), 0, 2, .5, 1))
