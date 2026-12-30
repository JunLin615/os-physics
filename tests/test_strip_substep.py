import unittest

from benchmarks.shoe_strip_product import compare as original
from benchmarks.shoe_strip_substep import compare


class Substep(unittest.TestCase):
    def test_one_step_control(self):
        a = compare(1, bins=2, shift_m=0.)
        b = original(bins=2, level=0)
        self.assertTrue(a["pair_exceeded"])
        for key in ("end_K", "exposure_K", "bath_J"):
            self.assertAlmostEqual(a["binned"][key], b["binned"][key], delta=1e-17)

    def test_translated_substeps(self):
        r = compare(2, bins=4)
        self.assertFalse(r["pair_exceeded"])
        self.assertLess(r["peak_residual_N"], 1e-10)
        self.assertLess(r["split_defect_J"], 1e-18)
        self.assertGreater(r["energy_J"], 0.)
        with self.assertRaises(ValueError):
            compare(3, bins=4)
