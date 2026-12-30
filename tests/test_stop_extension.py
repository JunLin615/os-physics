import unittest

import numpy as np

from benchmarks.stop_extension import coefficients, moments, study
from benchmarks.stop_ramp import slab


class Extension(unittest.TestCase):
    def test_spatial_moments_between_saves(self):
        u, weights = np.polynomial.legendre.leggauss(48)
        times = np.array([0., .25, 3., 10.])
        states = coefficients(times, 64)
        direct = slab(.01*(1+u), times, 64)
        for i in range(3):
            state = .7*states[i]+.3*states[i+1]
            rise = .7*direct[i]+.3*direct[i+1]
            np.testing.assert_allclose(moments(state),
                                       [weights @ rise/2, weights @ rise**2/2],
                                       atol=2e-12, rtol=0.)

    def test_discrete_thermal_bias(self):
        row = study(axial=3, steps=16)
        self.assertGreater(row["volume"]["impulse_range_N_s"][0], 0.)
        self.assertEqual(row["extension"]["impulse_range_N_s"], [0., 0.])
        self.assertGreater(row["volume_minus_extension_m"], 3e-9)
        self.assertNotIn("end_rise_K", row["extension"]["intervals"][0])

    def test_uniform_shift_at_all_samples(self):
        row = study(axial=2, steps=4, gap_m=500e-9)
        reference = row["extension"]
        # Compare the peak with a dense independent scalar evaluation,
        # retaining the corner traction offset via a zero-heat replay.
        from benchmarks.stop_footprint import geometry
        from benchmarks.stop_gradient import replay
        s = geometry(1, 1, 0, 2)
        zero = replay(s, [0., 10.], np.zeros((2, len(s["nodes_m"]))), 1e-6)
        offset = zero["detached_maxima"][0]["critical_gap_m"]
        u, w = np.polynomial.legendre.leggauss(40)
        t = slab(.01*(1+u), np.linspace(0., 10., 5), 64)
        temp = np.linspace(t[:-1], t[1:], 2001)
        sampled = offset+.006*((17.5e-6*temp-2e-6*temp**2) @ w).max()
        self.assertAlmostEqual(sampled, reference["detached_maxima"][0]["critical_gap_m"],
                               delta=1e-13)
