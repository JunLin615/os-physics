"""Check position derivatives and distinguish a touch from a unique crossing."""
from functools import partial
import unittest

import numpy as np

from benchmarks.base_probe_aperture_position import bernstein
from benchmarks.base_probe_aperture_root import line, localize
from benchmarks.base_probe_cubic import tip


class PositionRoot(unittest.TestCase):
    def test_affine_clock(self):
        # Reading in pm = 2*y + 0.5*offset + 0.25*rate ± 0.25.
        values = np.array([[-24., .5, .25, .25], [24., .5, .25, .25]])
        row = localize(values, np.array([[2., 0., 0., 0.]]))
        self.assertTrue(row["unique"])
        a, b = row["possible_mm"]
        self.assertTrue(-.506 < a <= -.5 and .5 <= b < .506)

    def test_touch(self):
        values = np.zeros((3, 4))
        values[:, 0] = [1, -1, 1]
        slopes = np.diff(values, axis=0)/12
        row = localize(values, slopes)
        self.assertFalse(row["unique"])
        a, b = row["possible_mm"]
        self.assertTrue(-.006 < a <= 0 <= b < .006)
        values[:, 0] += 1
        self.assertIsNone(localize(values, slopes)["possible_mm"])

    def test_row_derivative(self):
        measure = partial(tip, 2, 3, [0., 0., 1.])
        rows = line(measure, 3, (77, 54), 4)
        # y³ in mm³, clamped section removed. Mean = c³ + 4c.
        x = np.ones(12)
        y = np.linspace(0., 100., 7)
        field = np.kron([0., 0., 1.], np.kron(x, np.kron(y**3, np.ones(7))))
        c = 77+24*.37-12
        self.assertAlmostEqual(bernstein(3, .37) @ rows[:4] @ field, c**3+4*c)
        self.assertAlmostEqual(bernstein(2, .37) @ rows[4:] @ field, 3*c**2+4)

    def test_turn_before_zero(self):
        # (t−.25)²−.25 changes sign only at t=.75 on the unit interval.
        values = np.zeros((3, 4))
        values[:, 0] = [-.1875, -.4375, .3125]
        row = localize(values, 2*np.diff(values, axis=0), 0., 1.)
        self.assertLess(row["slope_pm_mm"][0], 0.)
        self.assertGreater(row["root_slope_pm_mm"][0], 0.)
        self.assertTrue(row["unique"])

    def test_one_sided_knot_slopes(self):
        from benchmarks.base_probe_aperture_vertical import controls
        from benchmarks.base_probe_aperture_position import boxes
        measure = partial(tip, 2, 3, [0., 0., 1.])
        segments = [z for _, z in boxes(12., 2)]
        # Displacement |z−50|. The point at 54 mm meets the knot when
        # the translation is −4 mm, reversing the one-sided derivative.
        z = abs(np.linspace(0., 100., 7)-50)
        field = np.kron([0., 0., 1.], np.kron(np.ones(12*7), z))
        for width, expected in ((0, [-1., 1.]), (4, [0., 0.])):
            data = (controls(measure, 4, segments, (77, 54), width) @ field).reshape(-1, 9)
            self.assertAlmostEqual(data[3, 4], data[4, 0])
            np.testing.assert_allclose([data[3, 8], data[4, 5]], expected, rtol=0, atol=1e-12)
