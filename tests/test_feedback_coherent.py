import unittest

import numpy as np

from benchmarks.feedback_coherent import rule, average


class Coherent(unittest.TestCase):
    def test_moments(self):
        # For density proportional to barycentric coordinate b, E[b^k]
        # is 6/((k+2)(k+3)) by integrating across the triangle.
        for i in range(3):
            x, m = rule(3, np.eye(3)[i])
            for k in range(4):
                self.assertAlmostEqual(m @ x[:, i]**k, 6/((k+2)*(k+3)))
        for w in ([0]*3, [1, -1, 1], [1, 1, np.inf], [1, 2]):
            with self.assertRaises(ValueError):
                rule(3, w)

    def test_phase_ramp(self):
        x, m = rule(16, [1]*3)
        # 2 integral_0^1 (1-u) exp(2 pi i u) du = i/pi.
        row = average(m, 2*np.pi*x[:, 1], np.ones(len(m)))
        np.testing.assert_allclose(row["mean_r"], [0., 1/np.pi], atol=1e-14)
        self.assertAlmostEqual(row["coherent_reflectance"], 1/np.pi**2)
        self.assertAlmostEqual(row["mean_reflectance"], 1.)
        self.assertAlmostEqual(row["bench_phase_rad"], np.pi/2)
        self.assertAlmostEqual(row["geometric_rad"], 2*np.pi/3)

    def test_null(self):
        row = average(np.array([.5, .5]), np.array([0., np.pi]), np.ones(2))
        self.assertIn("unresolved", row)
        self.assertNotIn("bench_phase_rad", row)
