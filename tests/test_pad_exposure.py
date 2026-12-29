import unittest

from benchmarks.pad_exposure import compare, exposure, pulse


class PadExposure(unittest.TestCase):
    def test_affine_and_dark(self):
        self.assertAlmostEqual(exposure([-2., 1., 4., 7.]), 2.5)
        dark = compare(pulse("outer", 1, 8, watts=0.))
        self.assertAlmostEqual(dark["hot_peak_K"], 300.)
        self.assertAlmostEqual(dark["exposure_rad"], 0., delta=1e-11)

    def test_shutter(self):
        rows = [compare(pulse(pad, 1, 8)) for pad in ("inner", "outer")]
        for row in rows:
            self.assertAlmostEqual(row["input_J"], 20.)
            self.assertGreater(abs(row["end_rad"]-row["exposure_rad"]), 1e-8)
            self.assertLess(row["worst_balance_J"], 1e-9)
        self.assertGreater(rows[0]["exposure_rad"], 0.)
        self.assertLess(rows[1]["exposure_rad"], 0.)
