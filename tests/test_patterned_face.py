import unittest

from benchmarks.patterned_face import heated_cube, measure


class PatternedFace(unittest.TestCase):
    def test_refine(self):
        with self.assertRaises(ValueError):
            heated_cube(3)
        previous = None
        for n in (2, 4, 8):
            self.assertEqual(len(heated_cube(n)["observe"]), 9)
            row = measure(n)
            self.assertAlmostEqual(row["mapped_W"], 1.)
            self.assertLess(abs(row["balance_W"]), 1e-9)
            self.assertLess(row["max_distance_m"], 1e-12)
            if previous:
                self.assertLess(row["nodal_rms_K"], previous["nodal_rms_K"]/3)
                self.assertLess(abs(row["growth_error_m"]), abs(previous["growth_error_m"])/3)
            previous = row
        self.assertLess(row["max_K"], .15)
        self.assertAlmostEqual(row["mean_growth_m"], 1e-6, delta=1.5e-9)
