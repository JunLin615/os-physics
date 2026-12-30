import unittest

import numpy as np

from benchmarks.base_probe_wave import echoes, request, series
from benchmarks.base_probe_wave_transfer import SIXTH
from benchmarks.base_probe_wave_prism import study


class FastEcho(unittest.TestCase):
    def test_registered_sensor(self):
        data = request(12, pulse=SIXTH)
        side = data["relative_probes"]["side"]
        self.assertEqual(side["windows_s"][1], [.00475, .00525])
        self.assertEqual(side["readout"], dict(tau_s=.00065, initial_m=61e-9))
        self.assertEqual(data["base_m_s2"][1], [-.9, 0., 0.])
        self.assertEqual(data["times_s"][1], .00075)

    def test_series(self):
        check, radius = series(pulse=SIXTH)
        self.assertLess(np.max(abs(check-echoes(SIXTH))), radius)
        self.assertLess(radius, 2e-13)

    def test_prism_transfer_fails(self):
        row = study(12, pulse=SIXTH)
        self.assertLess(max(map(abs, row["full_minus_line_m"])), 1e-14)
        errors = np.array(row["full_minus_echo_m"])*1e9
        np.testing.assert_array_equal(np.flatnonzero(abs(errors) > 10), [1, 2, 3, 4, 6, 7])
        self.assertAlmostEqual(errors[6], 122.527, delta=.001)
