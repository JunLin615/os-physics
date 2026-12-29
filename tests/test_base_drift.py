import unittest

import numpy as np

from benchmarks.base_drift import audit, request
from benchmarks.base_gauge_bounds import exact
from os_physics.solid_gauges import _rate_range, base_gauges


class SharedRate(unittest.TestCase):
    def test_raw_corner_before_anchor(self):
        a = dict(times_s=[0., .8, 3.], window_s=[0., 3.], samples=dict(times_s=[1.]),
                 strain=[0., 0., 0.])
        b = dict(a, strain=[0., 1., 0.])
        result = _rate_range(a, b, anchor_s=2., rate_ppm=[-500000, 500000], panels=1)
        self.assertAlmostEqual(result["witnesses"]["max"]["rate_ppm"], 200000.)
        self.assertEqual(result["interpolation_bound"], 0.)
        np.testing.assert_allclose(result["enclosure"], [.625, 1.])

    def test_filter_interior_turn(self):
        # y=2exp(-t)+t-1 reaches its minimum at log(2).
        a = dict(times_s=[0., 2.], window_s=[0., 2.], samples=dict(times_s=[1.]),
                 strain=[0., 0.])
        b = dict(a, strain=[0., 2.], readout=dict(tau_s=1., initial_strain=1.))
        def run(n):
            return _rate_range(a, b, anchor_s=0., rate_ppm=[-500000, 500000], panels=n)
        self.assertLess(run(8)["enclosure"][0], np.log(2.))
        self.assertGreater(run(8)["witnesses"]["min"]["indicated_strain"], np.log(2.))
        self.assertAlmostEqual(run(8)["interpolation_bound"], 4*run(16)["interpolation_bound"])

    def test_modal_limits(self):
        out = audit()
        # Independent closed form at off-grid rates across the full interval.
        rates = np.linspace(-.002, .002, 10002)
        total = np.zeros_like(rates)
        for square in (4000., 12000.):
            def channel(delay, tau):
                t = np.array([.01,.03,.05])+delay
                return exact(t+rates[:, None]*(t-.03), tau, square).mean(axis=1)/2
            mode = channel(.001, .012)-channel(0., .005)
            total += mode
        for key, signal in (("axial_enclosure", mode), ("full_from_reduced", total)):
            low, high = out[key]
            self.assertLessEqual(low, signal.min())
            self.assertGreaterEqual(high, signal.max())
        self.assertGreater(out["axial_enclosure"][0], 7.6e-6)
        self.assertLess(out["full_from_reduced"][1], 63e-6)

    def test_zero_and_invalid_rates(self):
        result = base_gauges(**request(3, 0., 1))["pairs"]["diagonal"]["sampled"]
        self.assertEqual(result["shared_rate_range"]["enclosure"], [result["indicated_strain"]]*2)
        for ppm in (1e6, -1., np.inf, 800000.):
            with self.assertRaises(ValueError):
                base_gauges(**request(3, ppm, 2))
