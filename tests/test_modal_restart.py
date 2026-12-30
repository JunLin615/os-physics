"""Independent oscillator controls for coarse endpoint restarts."""
from fractions import Fraction as Q
import unittest

from mpmath import mp
import numpy as np

from os_physics.modal_reduction import scan_waveforms, waveform_range


class Restart(unittest.TestCase):
    def test_oscillator_wrapping(self):
        ctx = mp.clone()
        ctx.dps = 60
        loads = [[[0, 1]]*3]
        widths = []
        for restart in (False, True):
            out, = scan_waveforms(
                np.eye(2), np.diag([1, 64]), [1, 64], np.eye(2), [1],
                [0, 1, 2], loads, [0, 1], loads, [0, 1], [0, 0],
                mass_per_s=0, stiffness_s=0, bits=64, subdivisions=4,
                interpolation_target_m=Q(1, 8192), restart=restart)
            wave, = out[1]["waveforms"]
            self.assertEqual(len(wave["times_s"]), 65)
            for i, (lo, hi) in enumerate(wave["samples_m"]):
                actual = (1-ctx.cos(ctx.mpf(i)/4))/64
                self.assertTrue(lo <= Q(str(actual)) <= hi)
            widths.append(max(b-a for a, b in wave["samples_m"]))
        self.assertLess(widths[1], widths[0])

    def test_drive_break_and_interior_knot(self):
        # q''+4q'+4q = triangular force, lag pole -2. Filtered unit
        # ramp has transform 2/[s²(s+2)³]. Integrate the impulse directly.
        ctx = mp.clone()
        ctx.dps = 60

        def ramp(t):
            if t <= 0:
                return 0
            return ctx.quad(lambda x: (t-x)*x*x*ctx.exp(-2*x), [0, t])

        loads = [[[0, 0], [0, 1], [0, 0]]]
        out, = scan_waveforms(
            np.eye(2), np.diag([1, 4]), [1, 4], np.eye(2), [1],
            [0, 1, 3], loads, [0, 1], loads, [0, 1], [4, 4], .5,
            mass_per_s=4, stiffness_s=0, subdivisions=2, local=True,
            knots_s=[Q(7, 5)], interpolation_target_m=Q(1, 1024),
            max_split=6, restart=True)
        wave, = out[1]["waveforms"]
        self.assertIn(Q(7, 5), wave["times_s"])
        for t in wave["times_s"]+[Q(11, 9), Q(9, 4)]:
            x = ctx.mpf(str(t))
            y = ramp(x)-ctx.mpf("1.5")*ramp(x-1)
            lo, hi = waveform_range([wave], [1], (t, t))["range_m"]
            self.assertTrue(lo <= Q(str(y)) <= hi)

    def test_full_response_on_unordered_times(self):
        from benchmarks.base_probe_signed_path import trace

        for invalid in ([], [[0]], [-.001], [.041], [float("nan")]):
            with self.assertRaises(ValueError):
                trace(1, invalid)
        y, report = trace(1, [.02, 0., .02])
        self.assertEqual(y[1], 0)
        self.assertEqual(y[0], y[-1])
        self.assertNotEqual(y[0], 0)
        self.assertLess(max(map(abs, report["expm_minus_residues_pm"])), 1e-4)
