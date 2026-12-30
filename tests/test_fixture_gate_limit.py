import json
import unittest

from benchmarks.fixture_gate_limit import bracket
from test_fixture_pulse_exposure import trace


class Limit(unittest.TestCase):
    def test_free_center_slope_and_symmetric_jitter(self):
        zero = trace([0, 4], 0, 0, 0)
        line = trace([0, 4], -2, 1, 0)
        traces = dict(base=zero, space=line, time=zero, both=line)
        a = dict(axis="coupled_layers", counts=[1]*4, mass="consistent", depth=2,
                 transfer_J=1e-7, substeps=1, stations_m=[],
                 rows={k: dict(duration_s=4, pulse_steps=1, first_pulse_J=[1]) for k in traces},
                 angle_traces=traces)
        b = dict(a, alpha_per_s=1.)
        def run(small, large):
            return bracket(a, b, 0, 2, .5, 1.5, small, large, signs=[1]*4, iterations=6)
        # Latest possible center has start 2-r and width 1.5-r.
        # Its worst change is (2-2r) + (1.5-2r)/2 - 2.
        r = run(.125, .375)
        json.dumps(r, allow_nan=False)
        self.assertEqual(r["radius_s"], [.25-1/256, .25])
        self.assertEqual(r["trials"][2]["status"], "excluded")
        self.assertIn("unresolved", run(.25, .375))
        with self.assertRaises(ValueError):
            run(.125, .5)
