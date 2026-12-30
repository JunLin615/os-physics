from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_modal_wave import study
from os_physics.modal_reduction import scan_waveforms


class Waveforms(unittest.TestCase):
    def test_step_peaks(self):
        for tau in (None, .5):
            coarse, fine = [study(tau, n)["rows"] for n in (6, 48)]
            for a, b in zip(coarse, fine, strict=True):
                for row in (a, b):
                    self.assertTrue(row["peak_inside"])
                    self.assertEqual(row["missed"], 0)
                self.assertLess(b["peak_abs_m"][1], a["peak_abs_m"][1])
            self.assertLess(coarse[0]["peak_abs_m"][0], coarse[0]["analytic_peak_m"])

    def test_unresolved_and_signed(self):
        loads = [[[0, 0, 1]]*3, [[0, 0, 2]]*3]
        read = [[0, 0, 1], [0, 0, -1]]
        a, b = scan_waveforms(
            np.eye(3), np.diag([1, 1, 4]), [1, 1, 4], np.eye(3), [1, 2], [0, 1, 3],
            loads, read, [loads[0]]*2, read, [0]*3, subdivisions=2,
            mass_per_s=0, stiffness_s=0)
        self.assertIn("unresolved", a[1])
        p, n = a[2]["waveforms"]
        self.assertEqual(p["times_s"], [0, Q(1, 2), 1, 2, 3])
        self.assertEqual(p["interpolation_m"], [Q(1, 32)]*2+[Q(1, 8)]*2)
        self.assertEqual(p["samples_m"], [(-y, -x) for x, y in n["samples_m"]])
        j = p["times_s"].index(p["witness_s"])
        self.assertEqual(p["peak_abs_m"][0], p["samples_m"][j][0])
        self.assertGreater(b[2]["readout_error_m"][0], 0)
        q = b[2]["waveforms"][0]
        self.assertEqual(q["interpolation_m"], p["interpolation_m"])
        self.assertGreater(q["peak_abs_m"][1], p["peak_abs_m"][1])

    def test_ramp_lag_and_projection(self):
        load = [[[0, 0], [0, 1]]]
        args = (np.eye(2), np.diag([1, 4]), [1, 4], np.eye(2), [1],
                [0, 1], load, [0, 1], load, [0, 2], [0, 0], 2)
        opts = dict(mass_per_s=0, stiffness_s=0)
        for count in (0, -1, True, 1.5):
            with self.assertRaises(ValueError):
                scan_waveforms(*args, subdivisions=count, **opts)
        data, = scan_waveforms(*args, subdivisions=1, **opts)
        self.assertGreater(data[1]["readout_error_m"][0], 0)
        self.assertLess(data[1]["waveforms"][0]["interpolation_m"][0], Q(13, 100))

    def test_adaptive_shared_grid_and_cap(self):
        load = [[[0, 1], [0, 1]]]
        read = [[1, 0], [0, -2]]
        args = (np.eye(2), np.diag([1, 4]), [1, 4], np.eye(2), [1],
                [0, 1], load, read, load, read, [0, 0])
        opts = dict(subdivisions=1, mass_per_s=0, stiffness_s=0)
        for bad in [dict(max_split=0), dict(max_split=True), dict(knots_s=[2]),
                    dict(interpolation_target_m=0), dict(interpolation_target_m=-1)]:
            with self.assertRaises(ValueError):
                scan_waveforms(*args, **opts, **bad)
        for cap in [2, 4]:
            out, = scan_waveforms(*args, **opts, knots_s=[1, .25, .25, 0],
                                  interpolation_target_m=Q(1, 64), max_split=cap)
            zero, wave = out[1]["waveforms"]
            self.assertEqual(zero["times_s"], wave["times_s"])
            self.assertEqual(max(zero["interpolation_m"]), 0)
            self.assertEqual(wave["times_s"][:2], [0, Q(1, 4)])
            self.assertEqual(len(wave["times_s"]), 2+min(cap, 3))
            self.assertEqual(wave["interpolation_m"][0], Q(1, 64))
            self.assertEqual(max(wave["interpolation_m"]) > Q(1, 64), cap == 2)

    def test_refined_lag_step(self):
        from os_physics.modal_reduction import waveform_range
        from mpmath import mp

        load = [[[0, 1], [0, 1]]]
        out, = scan_waveforms(
            np.eye(2), np.diag([1, 4]), [1, 4], np.eye(2), [1], [0, 4],
            load, [0, 1], load, [0, 1], [4, 4], .5, mass_per_s=4, stiffness_s=0,
            subdivisions=4, local=True, interpolation_target_m=Q(1, 512))
        wave, = out[1]["waveforms"]
        self.assertLessEqual(max(wave["interpolation_m"]), Q(1, 512))
        self.assertGreater(len(wave["times_s"]), 5)
        ctx = mp.clone()
        ctx.dps = 80
        # Unit step, mechanical double pole -2 and lag pole -2.
        for i in range(65):
            t = Q(i, 16)
            x = ctx.mpf(i)/16
            exact = (1-ctx.exp(-2*x)*(1+2*x+2*x**2))/4
            lo, hi = waveform_range([wave], [1], (t, t))["range_m"]
            self.assertTrue(lo <= Q(str(exact)) <= hi)
