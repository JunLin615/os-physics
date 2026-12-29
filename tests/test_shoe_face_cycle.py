import unittest

import numpy as np

from benchmarks.shoe_face import equations, study
from benchmarks.shoe_face_cycle import follow


class FaceCycle(unittest.TestCase):
    def test_equal_bath(self):
        # Uniform compressed equilibrium has stress but no stress increment.
        start = np.full(8, 12.)
        residual, inward, area = equations(start, 312.)(start, .1)
        self.assertAlmostEqual(area, 1e-4)
        np.testing.assert_allclose(residual, 0., atol=1e-12)
        np.testing.assert_allclose(inward, 0., atol=1e-12)

    def test_reverse(self):
        initial = study()["trials"][1]["end_K"]
        for n, expected in ((1, 56.731712), (2, 42.027298)):
            rows = follow(initial, subdivisions=n)
            self.assertEqual(len(rows), 3*n)
            for i, row in enumerate(rows):
                self.assertNotIn("unresolved", row)
                self.assertLess(row["production_error_K"], 1e-8)
                self.assertAlmostEqual(row["area_m2"], row["production_area_m2"], places=12)
                self.assertLess(abs(row["imbalance_J"]), 1e-9)
                self.assertEqual(row["inward_J"] > 0, n <= i < 2*n)
                self.assertEqual(row["start_K"], rows[i-1]["end_K"] if i else initial)
            self.assertAlmostEqual(rows[-1]["area_m2"]*1e6, expected, places=5)

    def test_domain(self):
        for options in (dict(dt_s=0), dict(subdivisions=1.5), dict(baths_K=[np.inf])):
            with self.assertRaises(ValueError):
                follow([300.]*8, **options)
