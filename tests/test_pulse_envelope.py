from fractions import Fraction as Q
import unittest

import mpmath

from benchmarks.pulse_envelope import challenge, solve
from benchmarks.pulse_prefix import inputs
from os_physics._mode_residual import _factor
from os_physics._pulse_envelope import _floor, _fraction, panels
from os_physics._pulse_windows import _adjoint
from os_physics.pulse_reference import mode_history


class PulseEnvelope(unittest.TestCase):
    def test_decay_and_centroid(self):
        capacity = ((Q(2), Q(1)), (Q(1), Q(2)))
        insulated = ((Q(1), Q(-1)), (Q(-1), Q(1)))
        self.assertEqual(_floor(capacity, insulated), 0)
        self.assertTrue(Q(999, 1000) < _floor(capacity, capacity) <= 1)
        pulse = Q(3, 4), Q(), Q(1), Q(4)
        self.assertEqual(_fraction(Q(), pulse, Q(), Q(1, 2)), Q(1, 2))
        s = dict(duration_s=1, conductance_W_K=[[2]], offsets_s=[.5], impulses_J=[[2]])
        bounds, end = panels([[1]], _factor([[1]], 1, strict=True), Q(1), s,
                             [Q(), Q(1, 4), Q(1, 2), Q(1)])
        self.assertEqual(bounds[0], 1)
        self.assertTrue(2 < bounds[1] < 3)
        self.assertTrue(.871 < end < .872)

    def test_cancel_only_coincident_inputs(self):
        s = dict(duration_s=1, conductance_W_K=[[0]], offsets_s=[.5, .5],
                 impulses_J=[[2], [-2]], support_s=[[.25, .75], [.25, .75]],
                 max_rate_per_s=[4, 4])
        spec = dict(terms=[dict(weights=[1], rates_per_s=[1])], windows_s=[[.25, .75]])
        row, = mode_history([[1]], [0], [s], spec)
        self.assertGreater(row["window_J_s"]["adjoint_upper"], 0)
        self.assertEqual(row["window_J_s"]["envelope_upper"], 0)
        self.assertEqual(row["window_J_s"]["joint"], [0, 0])
        s.update(offsets_s=[.5, .75], support_s=[[.25, .75], [.5, 1]])
        row, = mode_history([[1]], [0], [s], spec)
        self.assertGreater(row["window_J_s"]["envelope_upper"], 0)

    def test_sparse_cache(self):
        args = inputs(3, "skip")
        direct, reused = [], []
        _adjoint(*args, reuse=False, envelope=direct)
        _adjoint(*args, envelope=reused)
        self.assertEqual(direct, reused)
        self.assertEqual(reused[0], reused[3])
        self.assertGreater(reused[4], reused[0])

    def test_challenge(self):
        ctx = mpmath.mp.clone()
        ctx.dps = 70
        data = challenge()
        rows = solve(data)["mode_references"]["difference"]
        first = rows[0]["window_J_s"]
        self.assertLess(first["uniform_joint"][0], 0)
        self.assertGreater(first["joint"][0], .006)
        for spans in ([(0, 1, 1)], [(.25, .75, 2)], [(0, .25, 2), (.75, 1, 2)]):
            states = [0, 0, 0]
            totals = [0, 0, 0]
            for i, row in enumerate(rows):
                a, b = data["mode_references"]["difference"]["windows_s"][i]
                for j, k in enumerate([(1+1/16 if i == 0 else 2), 2-i, 1+i]):
                    def temperature(t):
                        return states[j]*ctx.exp(-k*t)+sum(
                            r*(ctx.exp(-k*(t-min(t, v)))-ctx.exp(-k*(t-u)))/k
                            for u, v, r in spans if u < t)
                    q = sum(r*max(0, min(b, v)-max(a, u)) for u, v, r in spans)
                    totals[j] += (-1)**i*(temperature(a)-temperature(b)+q)/k
                    states[j] = temperature(1)
                box = row["window_J_s"]
                lo, hi = box["joint"]
                self.assertTrue(lo <= totals[0]-totals[1] <= hi)
                self.assertLess(abs(totals[0]-totals[2]), box["envelope_upper"])
