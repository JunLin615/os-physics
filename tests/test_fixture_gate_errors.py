import unittest

from benchmarks.fixture_gate_limit import bracket
from test_fixture_pulse_exposure import trace


class TrajectoryError(unittest.TestCase):
    def test_negative_target_and_exact_threshold(self):
        zero = trace([0, 4], 0, 0, 0)
        traces = dict(base=zero, space=trace([0, 4], 2, -1, 0),
                      time=zero, both=trace([0, 4], 3, 0, 0))
        a = dict(axis="coupled_layers", counts=[1]*4, mass="consistent", depth=2,
                 transfer_J=1e-7, substeps=1, stations_m=[],
                 rows={k: dict(duration_s=4, pulse_steps=1, first_pulse_J=[1]) for k in traces},
                 angle_traces=traces)
        b = dict(a, alpha_per_s=1.)
        def solve(errors):
            return bracket(a, b, 0, 2, .5, 1.5, .0625, .1875, signs=[-1, 1, -1, 1],
                           errors_nrad=errors, iterations=5)
        # First change has adverse directed mean .75-3r-.375.
        r = solve([.375, 0., 0., 0.])
        self.assertEqual(r["radius_s"], [.125-1/256, .125])
        exposed = r["trials"][0]["adverse_changes_nrad"]
        self.assertEqual(exposed[0][0]-exposed[2][0], .375)
        self.assertEqual(a["angle_traces"]["space"][0]["tilt_nrad"], 2)
        for bad in ([0]*3, [-1]*4, [float("inf")]*4):
            with self.assertRaises(ValueError):
                solve(bad)
