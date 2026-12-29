import unittest

from benchmarks.pad_drift import CHECK, POINT, layouts, tetra
from benchmarks.pad_profile import profile


class PadProfile(unittest.TestCase):
    def test_layout_contrast(self):
        starts = [[0., .4, 60., 0., 18., 0., 0.], [-1., .7, 80., -.3, 22., 30., 1.]]
        truth = tetra(POINT, CHECK)[0]
        for name in ("loaded", "angled"):
            runs = layouts()[name]
            observed = [tetra(POINT, run)[1::2] for run in runs]
            for row in profile(runs, observed, 1.02, 12., starts):
                self.assertEqual(row["status"], "interior")
                self.assertAlmostEqual(row["check_N"], truth)
                self.assertAlmostEqual(row["candidate"]["slope_GPa_K"], -.14)
            for row in profile(runs, observed, 1.02, 0., starts):
                self.assertGreater(row["check_N"]-truth, 5.)
                if name=="loaded":
                    self.assertLess(row["chi_square"], 1.e-6)
                else:
                    self.assertGreater(row["chi_square"], 4.)

    def test_insufficient_data(self):
        row, = profile([(0., 0., .6)], [[0., 0.]], 1., 0., [[0., .4, 60., 0., 18., 0., 0.]])
        self.assertEqual(row["status"], "unresolved")
        self.assertNotIn("check_N", row)

    def test_excess_temperature(self):
        with self.assertRaises(ValueError):
            profile([(30., 0., .6)], [[0., 0.]], 1., 0., [[0., .4, 60., 0., 18., 0., 0.]])
