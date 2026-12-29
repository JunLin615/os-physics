import unittest

import numpy as np

from os_physics.solid_gauges import _rate_range


class AffineClock(unittest.TestCase):
    def setUp(self):
        self.a = dict(times_s=[0., 2.], window_s=[0., 2.], samples=dict(times_s=[1.]),
                      strain=[0., 0.])
        self.b = dict(self.a, strain=[0., 2.], readout=dict(tau_s=1., initial_strain=1.))

    def evaluate(self, b, panels=4):
        return _rate_range(self.a, b, anchor_s=0., rate_ppm=[-250000, 250000],
                           offset_s=[-.1, .1], panels=panels)

    def test_smooth_interior(self):
        # y=t-1+2exp(-t), so the minimum is attained at t=log(2).
        row = self.evaluate(self.b)
        point = row["witnesses"]["min"]
        self.assertAlmostEqual(point["indicated_strain"], np.log(2))
        self.assertAlmostEqual(1+point["rate_ppm"]*1e-6+point["offset_s"], np.log(2))
        self.assertLess(row["enclosure"][0], np.log(2))
        self.assertAlmostEqual(row["witnesses"]["max"]["indicated_strain"],
                               .35+2*np.exp(-1.35))
        self.assertAlmostEqual(row["interpolation_bound"], 2*.125**2/8)

    def test_moving_corner(self):
        b = dict(self.a, times_s=[0., 1.12, 2.], strain=[0., 1., 0.])
        coarse, fine = self.evaluate(b, 2), self.evaluate(b, 8)
        self.assertLess(coarse["witnesses"]["max"]["indicated_strain"], 1.)
        self.assertGreater(coarse["enclosure"][1], 1.)
        self.assertAlmostEqual(fine["witnesses"]["max"]["indicated_strain"], 1.)
        self.assertAlmostEqual(coarse["interpolation_bound"], 4*fine["interpolation_bound"])

    def test_combined_shutter(self):
        # Each source alone fits the shutter, but the corner does not.
        with self.assertRaisesRegex(ValueError, "shutter"):
            self.evaluate(dict(self.b, window_s=[.7, 1.3]))
