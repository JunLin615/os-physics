import unittest

import numpy as np

from benchmarks.feedback_linear import fraction, split


class Lab(unittest.TestCase):
    def test_known_axes(self):
        for angle in (0., 45., 70.):
            self.assertAlmostEqual(fraction(angle, 30., [0., 0., 1.]), .75)
        self.assertAlmostEqual(fraction(0., 0., [0., .1, 1.]), 0.)
        self.assertAlmostEqual(fraction(0., 45., [-.1, .1, 1.]), 1.)
        self.assertAlmostEqual(fraction(0., -45., [-.1, .1, 1.]), 0.)

    def test_orthogonal_pair(self):
        n = [.04, -.07, 1.]
        for a in (0., 60., 80.):
            for phi in np.linspace(-90., 90., 9):
                self.assertAlmostEqual(fraction(a, phi, n)+fraction(a, phi+90., n), 1.)

    def test_power(self):
        ray = dict(point_m=[.0001, .0001, 0.], power_W=.25)
        for f in (0., .25, .99, 1.):
            rays = split([ray], [f])
            self.assertTrue(all(r["point_m"] == ray["point_m"] and r["power_W"] > 0 for r in rays))
            self.assertAlmostEqual(sum(r["power_W"] for r in rays), .25)
        with self.assertRaises(ValueError):
            split([ray], [1.01])
