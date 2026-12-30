import unittest

import numpy as np
from scipy.linalg import expm

from benchmarks.panel_layer_pulse import _gain, compare, pulse, solve


class LayerPulse(unittest.TestCase):
    def test_convolution(self):
        for a in (1.25, 98., 100.01, 1e5):
            # State: thermal, sensor, sensor integral, constant.
            matrix = np.array([[-a, 0, 0, a], [100., -100., 0, 0],
                               [0, 1., 0, 0], [0, 0, 0, 0]])
            at_start = expm(.09*matrix)[:, -1]
            at_cut = expm(.01*matrix) @ at_start
            matrix[0, -1] = 0.
            at_end = expm(.01*matrix) @ at_cut
            self.assertAlmostEqual(_gain(a), (at_end[2]-at_start[2])/.02, places=10)
        with self.assertRaises(ValueError):
            _gain(100.)

    def test_split_and_signed_weights(self):
        args = 8, 4, 8, 2, 32
        report = compare(*args, outer=(0, 1))
        mixed = compare(*args, outer=(.25, .75))
        for end in mixed["endpoints"]:
            errors = end["errors_uK"]
            self.assertAlmostEqual(sum(errors[k][0] for k in ("load", "grid", "sampling")),
                                   errors["total"][0])
            self.assertEqual(errors["total"][1], errors["spatial"][1])
            for k, (v, r) in errors.items():
                lo, hi = report["ranges_uK"][k]
                self.assertLessEqual(lo, v-r+1e-8)
                self.assertGreaterEqual(hi, v+r-1e-8)
        inner, outer = report["endpoints"]
        self.assertAlmostEqual(inner["grid_modal_K"], outer["grid_modal_K"])
        self.assertLess(inner["smooth_K"], outer["smooth_K"])
        # Repeating each input segment must not change the modal window.
        row = solve(pulse(*args))["grid_probes"]["half"]
        for source, key in (("series", "staircase_K"), ("grid_modal", "grid_modal_K")):
            self.assertAlmostEqual(outer[key], row[source]["windows"][0]["mean_rise_K"])

    def test_rejections(self):
        with self.assertRaises(ValueError):
            compare(outer=(.5, .3))
        with self.assertRaises(ValueError):
            pulse(35, 10, 16, 2)
