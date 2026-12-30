"""Synthetic common-time contrasts and independent pole responses."""
from fractions import Fraction as Q
import unittest

from mpmath import mp

from benchmarks.base_probe_ritz_time import ramp
from os_physics.modal_reduction import waveform_range


def line(times, values, errors):
    return dict(times_s=times, samples_m=[(v, v) for v in values], interpolation_m=errors)


class WaveRange(unittest.TestCase):
    def test_different_meshes_and_signed_cancellation(self):
        a = line([0, 2], [0, 4], [0])
        b = line([0, 1, 3], [0, 1, 3], [0, 0])
        out = waveform_range([a, b], [1, -2], (Q(1, 3), 2))
        self.assertEqual(out["range_m"], (0, 0))
        self.assertEqual(out["peak_abs_m"], (0, 0))
        b["samples_m"][1] = (3, 4)
        out = waveform_range([a, b], [1, -2], (0, 2))
        self.assertEqual(out["range_m"], (-6, 0))
        self.assertEqual(out["peak_abs_m"], (4, 6))
        self.assertEqual(out["witness_s"], 1)

    def test_interior_extremum(self):
        # Upper envelope t + 4t(1-t), lower t - 4t(1-t).
        a = line([0, 1], [0, 1], [1])
        b = line([0, .5, 1], [0, 0, 0], [0, 0])
        out = waveform_range([a, b], [1, -1], (.25, .75))
        self.assertEqual(out["range_m"], (-Q(9, 16), Q(25, 16)))
        for t in [0, Q(1, 4), Q(3, 4), 1]:
            radius = 4*t*(1-t)
            out = waveform_range([a], [-1], (t, t))
            self.assertEqual(out["range_m"], (-t-radius, -t+radius))

    def test_invalid(self):
        a = line([0, 1], [0, 1], [0])
        for interval in [(-1, 1), (1, 0), (0, 2)]:
            with self.assertRaises(ValueError):
                waveform_range([a], [1], interval)
        for waves, gains in [([], []), ([a], []), ([line([0, 1], [0, 1], [-1])], [1])]:
            with self.assertRaises(ValueError):
                waveform_range(waves, gains, (0, 1))

    def test_instantaneous_confluent_poles(self):
        ctx = mp.clone()
        ctx.dps = 50
        # Double mechanical pole and identical lag pole at -2.
        system = ctx.matrix([[0, 1, 0, 0, 0], [-4, -4, 0, 1, 0],
                             [2, 0, -2, 0, 0], [0, 0, 0, 0, 1], [0]*5])
        for step, i in [(True, 3), (False, 4)]:
            response = ramp(ctx, ctx.mpf(4), ctx.mpf(4), ctx.one/2,
                            step=step, integrated=False)
            self.assertLess(abs(response(ctx.one)-ctx.expm(system)[2, i]), ctx.mpf("1e-45"))

    def test_local_lag_curvature(self):
        import numpy as np
        from benchmarks.base_probe_ritz_time import reference
        from os_physics.modal_reduction import scan_waveforms

        for damping in [0, 4, 100]:
            load = np.array([[0., 1.], [0., -1.], [0., 0.], [0., 0.]])
            times = [0, .5, 1, 5]
            traces = []
            for local in (False, True):
                out, = scan_waveforms(
                    np.eye(2), np.diag([1, 4]), [1, 4], np.eye(2), [1], times,
                    [load], [0, 1], [load], [0, 1], [damping]*2, .25, mass_per_s=damping,
                    stiffness_s=0, subdivisions=4, local=local)
                traces.append(out[1]["waveforms"][0])
            base, refined = traces
            self.assertEqual(base["samples_m"], refined["samples_m"])
            self.assertTrue(all(a <= b for a, b in zip(refined["interpolation_m"],
                                                        base["interpolation_m"], strict=True)))
            if damping:
                self.assertLess(sum(refined["interpolation_m"]), sum(base["interpolation_m"]))
            points = [Q(i, 32) for i in range(161)]
            values = reference([4], [1], load[:, 1:], times, .25, list(map(str, points)), 100,
                               decay=[damping], instantaneous=True)
            for t, x in zip(points, values, strict=True):
                lo, hi = waveform_range([refined], [1], (t, t))["range_m"]
                self.assertTrue(lo <= Q(str(x)) <= hi)

    def test_common_clock_two_starts(self):
        from benchmarks.base_probe_signed_wave import common_clock, sample_range

        a = line([0, Q(1, 4), 1], [0, Q(1, 4), 1], [0, 0])
        b = line([0, 1], [0, 0], [0])
        for t in [0, Q(1, 8), Q(1, 4), Q(1, 2), 1]:
            self.assertEqual(sample_range(a, t), (t, t))
        result = common_clock(a, b, [Q(1, 4), Q(1, 2)])
        lo, hi = result["change_pm"]
        # A(t)=t, B(t)=0. Offset cancels exactly, leaving rate/4.
        self.assertLessEqual(lo, 249975000000)
        self.assertGreaterEqual(hi, 250025000000)
        self.assertGreater(lo, result["independent_pm"][0])
        self.assertLess(hi, result["independent_pm"][1])
        self.assertEqual(result["samples"][0]["change_pm"], [249975000000]*2)
        self.assertEqual(result["samples"][-1]["change_pm"], [250000000000]*2)
