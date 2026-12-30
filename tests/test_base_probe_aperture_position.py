"""Verify continuous registration controls and a shared modal propagation."""
from functools import partial
import unittest

import numpy as np

from benchmarks.base_probe_aperture_clock import envelope
from benchmarks.base_probe_aperture_path import mean
from benchmarks.base_probe_aperture_position import bernstein, controls, study
from benchmarks.base_probe_cubic import tip


class Registration(unittest.TestCase):
    def test_exact_inside_cell(self):
        axis = [0., .8, .6]
        for degree, measure in ((3, partial(tip, 2, 3, axis)), (4, partial(mean, 4, axis))):
            a, b = .31, .73
            weights = np.kron(bernstein(degree, a), bernstein(degree, b))
            for width in (0, 4):
                coefficients = controls(measure, degree, 2., (77, 54), width)
                direct = measure((77+4*a-2, 54+4*b-2), width)
                np.testing.assert_allclose(weights @ coefficients, direct, rtol=0, atol=4e-15)

    def test_modal_batch(self):
        frequencies = np.array([400., 2400.])
        rows = np.array([[.2, -.3], [-1., 0.], [.5, .6]])
        time = [.0, .01, .04]
        forcing = np.array([[.2, .3], [-.1, .1], [0., 0.]])
        params = forcing, np.array([20., 21.]), time, .002, [[.004, .005], [.01, .011]]
        joint = envelope(frequencies, rows, *params, divisions=2)
        separate = [envelope(frequencies, row, *params, divisions=2) for row in rows]
        np.testing.assert_allclose(joint, np.stack(separate, axis=-1), rtol=1e-10, atol=1e-9)

    def test_invalid_geometry(self):
        with self.assertRaises(ValueError):
            study("Q3", 3)
        with self.assertRaises(ValueError):
            controls(None, 3, 2.001, (77, 54), 4)

    def test_crossings(self):
        from benchmarks.base_probe_aperture_position import boxes, rectangle
        measure = partial(tip, 2, 3, [0., .8, .6])
        regions = boxes(12, 2)
        self.assertEqual([r[1] for r in regions],
                         [(-12, -10), (-10, -8), (-8, -6), (-6, -4), (-4, -2), (-2, 12)])
        u, v = .21, .32
        weights = np.kron(bernstein(4, u), bernstein(4, v))
        for region in regions:
            y, z = [(1-t)*a+t*b for (a, b), t in zip(region, (u, v), strict=True)]
            for c in (54, 58):
                row = rectangle(measure, 4, region, (77, c), 4)
                direct = measure((77+y, c+z), 4)
                np.testing.assert_allclose(weights @ row, direct, rtol=0, atol=2e-15)
        with self.assertRaises(ValueError):
            boxes(21.01, 2)
