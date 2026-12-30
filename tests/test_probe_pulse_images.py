import unittest

import numpy as np

from benchmarks.probe_pulse_images import depth_mean, exposure, folded_mean, study


class ImageExposure(unittest.TestCase):
    def test_folded_ramp(self):
        sigma = np.array([.002, .05, .15])
        self.assertTrue(np.allclose(folded_mean(sigma, .1, .9), 0.))
        self.assertTrue(np.allclose(folded_mean(sigma), -folded_mean(sigma, .05, .45)))
        self.assertAlmostEqual(folded_mean(.001), .25)

    def test_axial_integral(self):
        from scipy.integrate import quad
        from scipy.special import ndtr
        a, b = 1/64, 1/128
        for s in (.001, .01, .15):
            expected = quad(lambda x: ndtr((a-x)/s)-ndtr((-a-x)/s), 0., b)[0]/(a*b)
            self.assertAlmostEqual(depth_mean(s, a, b), expected)
            self.assertAlmostEqual(depth_mean(s, b, a), expected)

    def test_modal_comparison(self):
        from benchmarks.probe_common_pulse import interval
        from benchmarks.probe_lag_transfer import spectrum
        rates, coeff, tail = spectrum(64, .75, 2048, 128)
        first, second = study()["centres"]
        self.assertGreater(first["margin_K"], 0.)
        self.assertLess(second["margin_K"], 0.)
        for row in (first, second):
            scales = [lag/tau for lag, tau in zip(row["lag_s"], (.0025, .0045))]
            bounds = interval(rates, coeff, tail, [(x, x) for x in scales],
                              row["window_s"][0]-.09, 1.)["rise_K"]
            self.assertTrue(bounds[0] <= row["rise_K"] <= bounds[1])

    def test_limits(self):
        with self.assertRaises(ValueError):
            exposure(.1, .11, .0025)
        with self.assertRaises(ValueError):
            exposure(.09, .11, .0025, images=0)
