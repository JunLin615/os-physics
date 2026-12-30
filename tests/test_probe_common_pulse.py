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

    def test_initial_mode_against_time_quadrature(self):
        from scipy.integrate import quad
        from benchmarks.probe_common_pulse import initial_response
        start, end = .088, .111
        rate = .1*(np.pi/2)**2
        spatial = sum(quad(lambda x: np.sin(np.pi*x/2), 1-w, 1)[0]/w
                      for w in (1/64, 1/128))/2
        band = initial_response((start, end), [[.8, 1.2]]*2)
        self.assertLess(band[0], band[1])
        for scale in (.8, .99, 1.2):
            def signal(t):
                return spatial*sum(weight*(np.exp(-rate*t)-tau*rate*np.exp(-t/tau))/(1-tau*rate)
                                   for weight, tau in ((.75, .0025*scale), (.25, .0045*scale)))
            result = quad(signal, start, end)[0]/(end-start)
            self.assertLessEqual(band[0]-1e-14, result)
            self.assertLessEqual(result, band[1]+1e-14)

    def test_signed_initial_amplitude(self):
        from benchmarks.probe_common_pulse import study
        # Exercise both signs without making a decision on the coarse series.
        for sign in (-1, 1):
            out = study(32, 8, initial_K=sign*.2, shift_s=4e-9, fast_ppm=.01, slow_ppm=.01)
            for row in out["rows"]:
                delta = np.subtract(row["rise_K"], row["pulse_only_K"])
                self.assertTrue(np.all(sign*delta > .19))
                self.assertLessEqual(delta[0], delta[1]+1e-14)
        with self.assertRaises(ValueError):
            study(initial_K=np.inf)
