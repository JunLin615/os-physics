import unittest

import numpy as np

from os_physics._stop_acceleration import _ceiling
from os_physics.stop_motion import solve


class Parabolas(unittest.TestCase):
    def test_asymmetric_extremum(self):
        # Physical duration 2. In normalized time acceleration is +4,-4,+4.
        x = np.linspace(0., 1., 33)
        p = 1.-x+2*x*x-4*np.maximum(0., x-.125)**2+4*np.maximum(0., x-.75)**2
        v = -1.+4*x-8*np.maximum(0., x-.125)+8*np.maximum(0., x-.75)
        arc = _ceiling(*(np.full(6, value) for value in (1., p[-1], -.5, v[-1]/2)), 2., np.ones(6))
        for t, expected in zip(x, p):
            np.testing.assert_allclose(arc(t, t), expected, atol=1.e-14)

    def test_random_acceleration(self):
        rng = np.random.default_rng(72)
        count = 80
        limits = np.tile([0., .1, 1., 10.], count//4)
        a = rng.uniform(-limits, limits, size=(128, count))
        start, speed = rng.normal(size=(2, count))
        h = 2.5
        dt = h/len(a)
        velocities = np.vstack((speed, speed+np.cumsum(dt*a, axis=0)))
        points = np.vstack((start, start+np.cumsum(dt*(velocities[1:]+velocities[:-1])/2, axis=0)))
        errors = rng.uniform(0., 1., size=(4, count))
        arc = _ceiling(start+errors[0], points[-1]+errors[1], speed+errors[2],
                       velocities[-1]-errors[3], h, limits)
        for i in range(16):
            self.assertTrue((arc(i/16, (i+1)/16) >= points[8*i:8*i+9].max(axis=0)-1.e-12).all())

    def test_hidden_excursion(self):
        args = (1., 1., [0, 1], [[0]*6]*2, [[0]*6]*2)
        with self.assertRaises(ValueError):
            solve(*args, parabolic_bounds=True)
        for n in (1, 2):
            out = solve(*args, acceleration_m_s2=[[1]*6], panels=32, joint_knots=True,
                        subdivisions=n, parabolic_bounds=True)
            self.assertLess(out["impulse_N_s"][1], .046)
            self.assertGreaterEqual(out["impulse_N_s"][1], 1/32)
