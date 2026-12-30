import unittest

import numpy as np

from benchmarks.shoe_shear_strip import compare
from os_physics.contact_front import integrate


class PrescribedReturn(unittest.TestCase):
    def test_strip(self):
        a, b = compare(0), compare(3)
        for row in (a, b):
            self.assertAlmostEqual(row["closed_m2"], 1e-5, delta=1e-18)
            self.assertEqual(row["closed_m2"], row["sliding_m2"])
            self.assertAlmostEqual(row["shear_cap_N"], .5)
            self.assertLess(np.linalg.norm(row["force_N"]), .5)
            self.assertAlmostEqual(row["stored_J"], 1e-7/6, delta=1e-20)
            self.assertAlmostEqual(sum(row["nodal_loss_J"]), row["loss_J"], delta=1e-20)
        self.assertGreater(a["error_N"], 4e-6)
        self.assertLess(b["error_N"], 2e-9)

    def test_uniform(self):
        for pressure, force, loss, stored in ((-1., 0., 0., 0.), (1., .5, 2., .25),
                                              (6., 2.5, 0., 6.25)):
            row = integrate([[0, 0], [1, 0], [0, 1]], [[0, 1, 2]], [pressure]*3,
                            [[3., 4.]]*3, 1., 1.)
            np.testing.assert_allclose(row["nodal_N"], [np.array([.6, .8])*force/3]*3)
            self.assertAlmostEqual(row["loss_J"], loss)
            self.assertAlmostEqual(row["stored_J"], stored)

    def test_invalid(self):
        args = ([[0, 0], [1, 0], [0, 1]], [[0, 1, 2]], [1.]*3, [[3., 4.]]*3)
        for mu, kt, level in ((-1., 1., 0), (.2, 0., 0), (.2, 1., -1)):
            with self.assertRaises(ValueError):
                integrate(*args, mu, kt, level)
