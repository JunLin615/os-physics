import unittest

import numpy as np

from os_physics.contact_partner import crossings, impulse


class EdgeTiming(unittest.TestCase):
    def setUp(self):
        self.f = [[0, 1, 2]]
        tri = [[0., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
        self.x = np.array([tri, tri])
        self.q = [[.2, .75, .2], [.2, .15, .2]]

    def test_hidden_exit_and_hidden_opening(self):
        # Both signs come from .2-t*(.75-.6*t).
        exact = (.75+np.array([-1., 1.])*np.sqrt(.75**2-4*.6*.2))/1.2
        for axis in (2, 0):
            x = self.x.copy()
            x[1, 1, axis] = 1.
            parts = crossings(x, self.f, self.q, 2.)
            self.assertEqual([r["active"] for r in parts], [True, False, True])
            self.assertEqual(parts[1]["face"], None if axis == 2 else 0)
            np.testing.assert_allclose([r["end_s"] for r in parts[:-1]], 2*exact, atol=1e-14)

    def test_interior_fold(self):
        # Both endpoints have positive determinant.
        self.x[1] *= -1.
        with self.assertRaises(ValueError):
            crossings(self.x, self.f, self.q, 1.)

    def test_shared_edge(self):
        tri = [[0., 0., 0.], [0., 1., 0.], [0., 1., 1.], [0., 0., 1.]]
        path = [[.1, .1, .1], [.1, .9, .9]]
        parts = crossings([tri, tri], [[0, 1, 2], [0, 2, 3]], path, 1.)
        self.assertEqual(parts, [dict(start_s=0., end_s=1., face=0, active=True)])

    def test_logarithmic_integral(self):
        self.x[:, 1, 0] = -1.
        self.x[1, 1, 1] = 2.
        path = [[0., .25, .25]]*2
        previous = np.inf
        for n in (1, 4, 8):
            r = impulse(self.x, self.f, path, 2., 2., n)
            self.assertLess(abs(r["impulse_Pa_s"]-np.log(2.)), r["radius_Pa_s"])
            self.assertLess(r["radius_Pa_s"], previous)
            previous = r["radius_Pa_s"]
        with self.assertRaises(ValueError):
            impulse(self.x, self.f, path, 2., 2., 0)

    def test_covered_time_and_pressure_differ(self):
        x = self.x.copy()
        x[1, 1, 2] = 1.
        exit_case = impulse(x, self.f, self.q, 1., 1.)
        self.assertAlmostEqual(exit_case["active_s"]+exit_case["outside_s"], 1.)
        self.assertAlmostEqual(exit_case["impulse_Pa_s"], .2*exit_case["active_s"])
        self.x[1, 1, 0] = 1.
        opened = impulse(self.x, self.f, self.q, 1., 1.)
        self.assertAlmostEqual(opened["active_s"], exit_case["active_s"])
        self.assertEqual(opened["outside_s"], 0.)
        # Integrate the positive part of the quadratic explicitly.
        a, b = (.75+np.array([-1., 1.])*np.sqrt(.75**2-4*.6*.2))/1.2
        primitive = lambda t: .2*t-.375*t*t+.2*t**3
        self.assertAlmostEqual(opened["impulse_Pa_s"], primitive(a)+primitive(1.)-primitive(b))
        self.assertLess(opened["impulse_Pa_s"], exit_case["impulse_Pa_s"])
