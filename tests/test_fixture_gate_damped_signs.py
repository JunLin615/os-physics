from copy import deepcopy
import unittest

from benchmarks.fixture_gate_loss import compare
from test_fixture_pulse_exposure import trace


class DampedSigns(unittest.TestCase):
    def test_same_gate_and_strict_margin(self):
        values = dict(base=0, space=1, time=0, both=-1)
        a = dict(axis="coupled_layers", counts=[1]*4, mass="consistent", depth=2,
                 transfer_J=1e-7, substeps=1, stations_m=[],
                 rows={k: dict(duration_s=4, pulse_steps=1, first_pulse_J=[1]) for k in values},
                 angle_traces={k: trace([0, 4], v, 0, 0) for k, v in values.items()})
        a["angle_traces"]["space"] = trace([0, 4], -1.5, 1, 0)
        b = deepcopy(a)
        b["alpha_per_s"] = 1.
        b["angle_traces"]["space"] = trace([0, 4], 1.5, -1, 0)

        def table(m):
            r = compare(a, b, 0, 2, 1, .5, 1.5, sign_margin_nrad=m)
            return {tuple(x["signs"]): x["status"] for x in r["signs"]["patterns"]}
        result = table(.25)
        self.assertEqual(len(result), 16)
        self.assertEqual(result[1, -1, -1, -1], "witnessed")
        self.assertEqual(result[-1, -1, 1, -1], "witnessed")
        self.assertEqual(result[1, -1, 1, -1], "excluded")
        self.assertTrue(all(s == "excluded" for s in table(1).values()))
        with self.assertRaises(ValueError):
            table(-1)
