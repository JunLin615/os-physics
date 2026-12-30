import unittest

import numpy as np

from os_physics.contact_front import integrate


class StickArea(unittest.TestCase):
    def setUp(self):
        self.x = np.array([[0., 0.], [1., 0.], [0., 1.]])

    def run_case(self, trial, p, count):
        return integrate(self.x, [[0, 1, 2]], p, trial, 1., 1., directions=count)

    def test_interior_disk(self):
        # A radius .1 disk centered at (.3,.3) is missed at every sample.
        exact = .5-.01*np.pi
        gap = .5
        for n in [4, 8, 16, 32, 64]:
            row = self.run_case(self.x-.3, [.1]*3, n)
            self.assertEqual(row["sliding_m2"], .5)
            a, b = row["sliding_interval_m2"]
            self.assertLess(a, exact)
            self.assertGreater(b, exact)
            self.assertLess(b, row["sliding_m2"])
            self.assertLess(b-a, gap)
            gap = b-a
            self.assertAlmostEqual(row["stick_inner_m2"], .005*n*np.sin(2*np.pi/n))
            self.assertAlmostEqual(row["stick_outer_m2"], .01*n*np.tan(np.pi/n))

    def test_affine_limit(self):
        # p=1-2x, closed x<.5 and sticking for x<=.25.
        row = self.run_case([[.5, 0.]]*3, [1., -1., 1.], 8)
        self.assertAlmostEqual(row["closed_m2"], .375)
        self.assertAlmostEqual(row["stick_outer_m2"], .25-.25**2/2)
        self.assertLess(row["stick_inner_m2"], row["stick_outer_m2"])

    def test_uniform_and_invalid(self):
        row = self.run_case([[0., 1.]]*3, [1.]*3, 5)
        self.assertEqual(row["sliding_interval_m2"], [0., 0.])
        for bad in (2, True, 3.2):
            with self.assertRaisesRegex(ValueError, "directions"):
                self.run_case(self.x, [1.]*3, bad)
