import unittest

from benchmarks.fixture_gate_limit import bracket
from test_fixture_pulse_exposure import trace


class TimingRatio(unittest.TestCase):
    def test_separate_width_radius(self):
        zero = trace([0, 4], 0, 0, 0)
        line = trace([0, 4], -2, 1, 0)
        traces = dict(base=zero, space=line, time=zero, both=line)
        a = dict(axis="coupled_layers", counts=[1]*4, mass="consistent", depth=2,
                 transfer_J=1e-7, substeps=1, stations_m=[],
                 rows={k: dict(duration_s=4, pulse_steps=1, first_pulse_J=[1]) for k in traces},
                 angle_traces=traces)
        b = dict(a, alpha_per_s=1.)
        def solve(k):
            return bracket(a, b, 0, 2, .5, 1.5, .125, .375, signs=[1]*4,
                           width_scale=k, iterations=6)
        # Best worst-case affine change is .75-(2+k)r.
        r = solve(.5)
        self.assertEqual(r["radius_s"], [76/256, 77/256])
        self.assertEqual(r["width_radius_s"], [76/512, 77/512])
        for bad in (0., -1., float("inf"), float("nan")):
            with self.assertRaises(ValueError):
                solve(bad)
