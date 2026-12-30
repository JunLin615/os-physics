import unittest

import numpy as np

from benchmarks.base_probe_wave import echoes
from benchmarks.base_probe_wave_dispersion import study
from benchmarks.base_probe_wave_space import axial
from benchmarks.base_probe_wave_transfer import SIXTH


class LineDispersion(unittest.TestCase):
    def test_independent_consistent_mass(self):
        for n in (1, 12, 24, 48):
            row = study(n)
            expected = axial(n, SIXTH)[-1]-echoes(SIXTH)
            np.testing.assert_allclose(row["total_m"], expected, atol=1e-15, rtol=0.)
        with self.assertRaises(ValueError):
            study(0)

    def test_seventh_gate_frequency(self):
        for n, passes in ((24, False), (48, True)):
            row = study(n)
            self.assertEqual(all(row["within"]), passes)
            self.assertGreater(row["frequency_m"][6], .95*row["total_m"][6])
            parts = [row[key] for key in ("retained_minus_exact_m", "frequency_m", "coupling_m")]
            np.testing.assert_allclose(np.sum(parts, axis=0), row["total_m"], atol=1e-20, rtol=0.)

    def test_equal_shift_and_narrow_gate(self):
        self.assertTrue(study(48, 50)["within"][6])
        self.assertFalse(study(48, 50, -100)["within"][6])
        with self.assertRaises(ValueError):
            study(48, 0, -1500)
