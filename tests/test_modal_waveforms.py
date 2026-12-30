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
