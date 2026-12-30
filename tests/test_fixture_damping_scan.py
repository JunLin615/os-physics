import unittest

from benchmarks.fixture_damping_scan import scan
from test_fixture_pulse_exposure import trace


class Path(unittest.TestCase):
    def test_clock_changes_missing_runs_and_ties(self):
        zero = trace([0, 4], 0, 0, 0)
        const = trace([0, 4], 1, 0, 0)
        traces = dict(base=zero, time=zero, space=const, both=const)
        a = dict(axis="coupled_layers", counts=[1]*4, mass="consistent", depth=2,
                 transfer_J=1e-7, substeps=2, stations_m=[],
                 rows={k: dict(duration_s=4, pulse_steps=1, first_pulse_J=[1]) for k in traces},
                 angle_traces=traces)
        # Mean t-3 ranges from -2.75 to -0.25 over this clock box.
        b = dict(a, beta_s=1., angle_traces=dict(traces, space=trace([0, 4], -3, 1, 0)))
        def run(*runs, error=0.):
            return scan(runs, 0, 2, .5, 1.5, error_nrad=error)
        self.assertEqual(run(a, b)["reversals"], [dict(samples=[0, 1], total_steps=4),
                                                 dict(sample=1, total_steps=[4, 8])])
        self.assertEqual(run(a, b, error=.25)["reversals"], [])
        gap = run(a, dict(a, unresolved="missing history"), b)
        self.assertEqual(gap["samples"][1]["unresolved"], "missing history")
        self.assertEqual(gap["reversals"], [dict(sample=2, total_steps=[4, 8])])
        with self.assertRaises(ValueError):
            run(a, dict(b, depth=3))
