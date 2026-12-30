import unittest

import numpy as np

from benchmarks.feedback_spot import L, footprint, curved_edge


class Spot(unittest.TestCase):
    def test_flat_cut_and_moment(self):
        zero = np.zeros((6, 3))
        for n in (1, 2, 3, 8):
            report, rays = footprint(n, zero, 45.)
            self.assertAlmostEqual(report["intercepted_W"], .5)
            self.assertAlmostEqual(report["missed_W"], .5)
            for axis in (0, 1):
                mean = sum(r["power_W"]*r["point_m"][axis] for r in rays)/.5
                self.assertAlmostEqual(mean, L*(.42+.16/3), places=15)
            self.assertAlmostEqual(curved_edge(zero, 45.), .5)

    def test_translation(self):
        u = np.tile([0., 0., -L*.01], (6, 1))
        expected = 1-.5*(.15/.16)**2
        self.assertAlmostEqual(footprint(3, u, 45.)[0]["intercepted_W"], expected)
        self.assertAlmostEqual(curved_edge(u, 45.), expected)

    def test_curved_boundary(self):
        u = np.zeros((6, 3))
        u[4, 0] = -L*.001
        exact = curved_edge(u, 0.)
        self.assertLess(exact, .5)
        errors = [abs(footprint(n, u, 0.)[0]["intercepted_W"]-exact) for n in (1, 4, 16)]
        self.assertLess(errors[1], errors[0])
        self.assertLess(errors[2], errors[1])
        u[4, 0] = -L
        with self.assertRaises(RuntimeError):
            footprint(3, u, 45.)
