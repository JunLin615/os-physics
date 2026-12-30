"""Continuous time and physical aperture controls."""
import unittest

import numpy as np

from benchmarks.base_probe_aperture_history import peak, samples
from benchmarks.base_sync import _propagate


class History(unittest.TestCase):
    def test_step(self):
        # q = 1 - cos(t), y' + y = q.
        data = list(samples(np.ones(1), np.ones((2, 1)), [0., 4.], np.zeros(1), 1., .21))
        t, y = map(np.asarray, zip(*data))
        np.testing.assert_allclose(y[:, 0], 1-.5*(np.cos(t)+np.sin(t)+np.exp(-t)),
                                   atol=5e-15, rtol=0)
        with self.assertRaises(ValueError):
            list(samples(np.ones(1), np.ones((2, 1)), [0., 4.], -np.ones(1), 1., .21))

    def test_ramps(self):
        square, decay = np.array([13., 17.]), np.array([1., 2.])
        times = [0., .03, .04, .9]
        force = np.array([[1., 2.], [-1., 4.], [3., 2.], [0., 0.]])
        t, y = map(np.asarray, zip(*samples(square, force, times, decay, .1, .01)))
        exact = _propagate(square, np.eye(2), force, times, t, decay, .1, False)
        np.testing.assert_allclose(y, exact, atol=2e-15, rtol=0)

    def test_peak(self):
        # At z=4 the negative signal -(1 + t(1-t)) peaks between samples.
        # An interior Bernstein control is not an attained reading.
        controls = np.array([[0., 0., -2., 0., -1.]]*2)
        out = peak([0., 1.], controls, np.full(5, 2.), [(2., 4.)])
        self.assertEqual(out["peak_pm"], [1., 2.25])
        self.assertEqual(out["signed_pm"], -1.)
        self.assertEqual(out["shift_mm"], 4.)

    def test_refinement(self):
        # A quartic 16*u²*(1-u)² reaches one exactly at the midpoint.
        controls = np.array([[0., 0., 8/3, 0., 0.]]*2)
        both = np.hstack((controls*.5, controls))
        out = peak([0., 1.], both, np.zeros(10), [(-1., 2.), (2., 6.)], levels=3)
        np.testing.assert_allclose(out["peak_pm"], [1., 1.], rtol=0, atol=1e-15)
        self.assertEqual(out["shift_mm"], 4.)
