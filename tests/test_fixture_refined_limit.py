import unittest

from benchmarks.fixture_gate_limit import bracket
from test_fixture_pulse_exposure import trace


class AdjacentLosses(unittest.TestCase):
    def test_finer_level_controls_the_common_box(self):
        zero = trace([0, 4], 0, 0, 0)
        line = trace([0, 4], -2, 1, 0)
        const = trace([0, 4], 1, 0, 0)
        traces = dict(base=zero, space=const, time=zero, both=const)
        a = dict(axis="coupled_layers", counts=[1]*4, mass="consistent", depth=2,
                 transfer_J=1e-7, substeps=1, stations_m=[],
                 rows={k: dict(duration_s=4, pulse_steps=1, first_pulse_J=[1]) for k in traces},
                 angle_traces=traces)
        b = dict(a, alpha_per_s=1.)
        c = dict(a, substeps=2)
        d = dict(b, substeps=2, angle_traces=dict(traces, both=line))

        def run(**kw):
            return bracket(a, b, 0, 2, .5, 1.5, .125, .375, signs=[1]*6, iterations=4, **kw)

        # Only the damped third level constrains the gate. Worst signed
        # mean at the latest admissible center is 0.75 - 3r.
        r = run(refined=[c, d])
        self.assertEqual(r["total_steps"], [2, 4, 8])
        self.assertEqual(r["radius_s"], [.25-1/64, .25])
        self.assertEqual(len(r["trials"][0]["worst"]), 6)
        shifted = run(refined=[c, d], errors_nrad=[0]*5+[.1875])
        self.assertEqual(shifted["radius_s"], [.1875-1/64, .1875])
        with self.assertRaises(ValueError):
            run(refined=[d, c])
        with self.assertRaises(ValueError):
            run(refined=[c, dict(d, angle_traces=dict(traces, space=line))])
        failed = run(refined=[c, dict(d, unresolved="incomplete")])
        self.assertEqual(failed["unresolved"], [None, "incomplete"])
