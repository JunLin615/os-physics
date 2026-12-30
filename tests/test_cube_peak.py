import unittest

import numpy as np

from benchmarks.cube_peak import peak, study


class Peak(unittest.TestCase):
    def test_uniform_peak(self):
        q = np.full((2, 4, 4), 1e13)
        exact = 1e13*(40e-9)**2/2
        for decay in (4., 12.):
            row = peak(q, 32, 64, decay)
            self.assertLessEqual(row["lower_K"], exact)
            self.assertGreaterEqual(row["upper_K"], exact)
            self.assertAlmostEqual(row["point_m"][2], 20e-9, delta=1e-18)
        with self.assertRaises(ValueError):
            peak(-q, 32, 64)

    def test_split(self):
        coarse, fine = study(), study(64, 128)
        a, b = fine["shares"]["inner"]
        c, d = fine["shares"]["outer"]
        self.assertTrue(c <= a < .64 < b <= d)
        self.assertGreater(fine["worst_lower_K"], .0054)
        self.assertLess(fine["worst_upper_K"], .0055)
        self.assertLess(coarse["worst_lower_K"], fine["worst_lower_K"])
        self.assertGreater(coarse["worst_upper_K"], fine["worst_upper_K"])
        self.assertLess(fine["worst_lower_K"], fine["worst_upper_K"])

    def test_no_inner_witness(self):
        row = study(interval=(.004, .004))
        self.assertIsNone(row["shares"]["inner"])
        self.assertNotIn("worst_lower_K", row)
        self.assertIn("worst_upper_K", row)
        row = study(interval=(.1, .2))
        self.assertIsNone(row["shares"]["outer"])
        self.assertNotIn("worst_upper_K", row)
