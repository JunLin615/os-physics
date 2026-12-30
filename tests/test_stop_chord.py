import unittest

import numpy as np

from benchmarks.stop_chord import sensitivity, study, temperature_error
from benchmarks.stop_footprint import geometry
from benchmarks.stop_ramp import slab


class Chord(unittest.TestCase):
    def test_between_saves(self):
        x = .02*np.arange(1, 32)/32
        times = np.linspace(0., 10., 17)
        fine = slab(x, np.linspace(0., 10., 257), 128)
        for modes, expected in ((1, .69642207828), (16, .17434364940)):
            values = slab(x, times, modes)
            bounds = temperature_error(times, values, modes)
            self.assertAlmostEqual(float(bounds.max()), expected, places=9)
            for i, bound in enumerate(bounds):
                chord = np.linspace(values[2*i], values[2*i+2], 33)
                self.assertTrue(np.all(abs(fine[32*i:32*i+33]-chord) <= bound+1e-12))

    def test_uniform_strain(self):
        response, tangent, stiffness = sensitivity(geometry(1, 1, 0, 2))
        np.testing.assert_allclose(response.sum(axis=1), .02*.6, atol=1e-12, rtol=0)
        self.assertAlmostEqual(tangent, 26.5e-6, places=14)
        np.testing.assert_allclose(stiffness.sum(), 5e8)

    def test_common_exact_history(self):
        a, b = [study(axial=1, steps=n, gap_m=400e-9) for n in (4, 8)]
        for key in ("continuous_critical_gap_m", "continuous_impulse_N_s"):
            self.assertLessEqual(max(a[key][0], b[key][0]), min(a[key][1], b[key][1]))
        self.assertLess(b["impulse_error_N_s"], a["impulse_error_N_s"])
