import unittest

import numpy as np

from benchmarks.fixture_flux import flux, offset, study


class PlateFlux(unittest.TestCase):
    def test_manufactured_field(self):
        x, y, z = .019, .003, .001
        h = 1e-18j
        self.assertEqual(offset(x, y, .004), 0.)
        self.assertAlmostEqual((100*offset(x, y, h)/h).real, flux(x, y), places=9)
        self.assertAlmostEqual((offset(.02+h, y, z)/h).real, 0., places=10)
        self.assertAlmostEqual((offset(x, .008+h, z)/h).real, 0., places=10)
        center = np.array([x, y, z])
        step = 1e-6
        laplace = sum(offset(*(center+d))+offset(*(center-d))-2*offset(*center)
                      for d in step*np.eye(3))/step**2
        self.assertLess(abs(laplace), .001)

    def test_common_corners_and_boundary_moments(self):
        result = study()
        self.assertEqual(result["exact_W"], .4)
        self.assertAlmostEqual(result["exact_shoe_W"], .04-.0128/np.pi)
        for row, bound in zip(result["rows"], (4e-5, .004)):
            self.assertEqual(row["corner_count"], 315)
            for key in ("power_error_W", "x_moment_error_Wm", "shoe_error_W", "balance_W"):
                self.assertLess(abs(row[key]), 1e-12)
            self.assertLess(row["max_corner_error_K"], bound)

    def test_local_error_can_survive_global_balance(self):
        brick = study(order=2)["rows"][0]
        self.assertLess(abs(brick["power_error_W"]), 1e-12)
        self.assertGreater(abs(brick["shoe_error_W"]), 1e-7)
        with self.assertRaises(ValueError):
            study(order=1)
