from fractions import Fraction as F
import unittest

import numpy as np

from benchmarks.probe_common_pulse import interval
from benchmarks.probe_lag_transfer import spectrum
from os_physics._grid_probes import _window_weights


class SharedPulse(unittest.TestCase):
    def test_shift_width_and_filter(self):
        rate, coeff, _ = spectrum(64, .75, 64, 16)
        box = [[1., 1.], [1.0009375]*2]
        shift, clock = F(1, 10000), F(999, 1000)
        row = interval(rate, coeff, 0., box, shift, clock)
        start, width = .09*.999+.0001, .02*.999
        off = start+width-.1
        rise = 0.
        for tau, w in ((.0025, .75), (.0045*1.0009375, .25)):
            on = _window_weights(rate, tau, start, width)[2]
            after = _window_weights(rate, tau, 0., off)[2]
            rise += w*np.sum(coeff*(on-after*off/width))
        np.testing.assert_allclose(row["rise_K"], rise, rtol=0., atol=1e-12)

    def test_band_contains_interior_and_tail(self):
        rate, coeff, tail = spectrum(64, .75, 128, 16)
        band = interval(rate, coeff, tail, [[.99, 1.01]]*2, F(0), F(1))
        center = interval(rate, coeff, tail, [[1., 1.]]*2, F(0), F(1))
        self.assertLess(band["rise_K"][0], center["rise_K"][0])
        self.assertGreater(band["rise_K"][1], center["rise_K"][1])
        with self.assertRaises(ValueError):
            interval(rate, coeff, tail, [[1., 1.]]*2, F(1), F(1))
