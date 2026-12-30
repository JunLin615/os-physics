import unittest

import numpy as np

from benchmarks.axial_defect import BETA, H, mechanical, study, thermal


class Defect(unittest.TestCase):
    def test_polynomial_residual(self):
        rng = np.random.default_rng(54)
        dt = 0.12
        u = rng.uniform(-1.0, 10.0, size=(4, 3, 6))
        f = rng.uniform(1.0, 90.0, size=(4, 3))
        f[:, 0] = 0
        bath = np.array([320.0, 315.0, 312.0])
        dx = 0.02 / 6
        limit = thermal(u, f, bath, dt)
        magnitude, minimum, off = mechanical(u, f, 2000.0)
        for t in np.linspace(0.0, 1.0, 101):
            s = 1 - t
            w = np.array([s**3, 3 * t * s * s, 3 * s * t * t, t**3])
            dw = (
                np.array(
                    [
                        -3 * s * s,
                        3 * s * s - 6 * t * s,
                        6 * t * s - 3 * t * t,
                        3 * t * t,
                    ]
                )
                / dt
            )
            y = (w @ u.reshape(4, -1)).reshape(3, 6)
            dy = (dw @ u.reshape(4, -1)).reshape(3, 6)
            force = w @ f
            pressure = np.exp(BETA * force)
            q = (bath / pressure - 300 - y[:, -1]) / (
                1 / (4000 + 100 * force) + dx / 20
            )
            flux = np.column_stack((np.zeros(3), 10 / dx * np.diff(y, axis=1), q))
            defect = dy - np.diff(flux, axis=1) / (1e6 * dx)
            self.assertTrue(np.all(np.mean(abs(defect), axis=1) <= limit))
            slack = H @ force + 2000 - 400 * ((300 + y.mean(axis=1)) * pressure - 300)
            self.assertTrue(np.all(slack >= minimum))
            self.assertLessEqual(
                np.linalg.norm(np.where(off, np.minimum(slack, 0), slack)), magnitude
            )

    def test_static_bath(self):
        f = np.zeros((4, 3))
        u = np.zeros((4, 3, 2))
        self.assertEqual(mechanical(u, f, 2000.0)[0], 0.0)
        np.testing.assert_array_equal(thermal(u, f, np.full(3, 300.0), 1.0), 0.0)

    def test_limit(self):
        row = study(cells=3, rtol=1e-5, limit=1e-12)
        self.assertIn("unresolved_step_s", row)
