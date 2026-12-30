import unittest

import numpy as np

from benchmarks.stop_hidden import setup
from benchmarks.stop_line import study as gauss
from benchmarks.stop_line_time import study


class LineTime(unittest.TestCase):
    def test_uniform_split_at_release(self):
        _, reference = setup(1)
        report = study(skew_nm=0., load_N=0., panels=2)
        # A rounded penetration near release can change the estimated
        # width even when the chord value matches the analytic integral.
        self.assertAlmostEqual(np.mean(report["full_impulse_N_s"]), reference["impulse_N_s"], places=10)
        self.assertAlmostEqual(np.mean(report["offset_m"]), 0., places=12)
        report = study(skew_nm=0., load_N=0., panels=16)
        np.testing.assert_allclose(report["full_impulse_N_s"], reference["impulse_N_s"], atol=1.e-8)
        np.testing.assert_allclose(report["offset_m"], 0., atol=1.e-9)

    def test_time_and_mesh(self):
        for layers, sign in ((1, -1), (2, 1)):
            estimate = gauss(layers=layers, skew_nm=-.25, order=16)
            report = study(layers=layers, panels=32)
            for key, value in (("full_impulse_N_s", estimate["impulse_N_s"]),
                               ("offset_m", estimate["center_m"][2]-.005)):
                lo, hi = report[key]
                self.assertLess(lo, value)
                self.assertGreater(hi, value)
            self.assertTrue(all(sign*x > 0 for x in report["offset_m"]))

    def test_window(self):
        with self.assertRaisesRegex(ValueError, "pulse"):
            study(skew_nm=100.)
