import unittest

import numpy as np

from benchmarks.feedback_coherent import area_ratio, average, rule


class FaceArea(unittest.TestCase):
    def test_curve(self):
        vertices = np.eye(3)
        vertices[2] = 0.
        edges = np.array([[1, 0], [1, 2], [0, 2]])
        def motion(x):
            # X = x+x², Y = y, Z = 2y. Area scale sqrt(5)(1+2x).
            return np.column_stack((x[:, 0]**2, np.zeros(len(x)), 2*x[:, 1]))
        data = dict(displacement_m=motion(vertices), mid_edges=edges,
                    mid_displacement_m=motion(vertices[edges].mean(axis=1)))
        points, mass = rule(6, [1]*3)
        ratio = area_ratio(points, vertices, [0, 1, 2], data)
        np.testing.assert_allclose(ratio, np.sqrt(5)*(1+2*points[:, 0]))
        self.assertAlmostEqual(mass @ ratio, np.sqrt(5)*5/3)

    def test_near_cancellation(self):
        args = np.array([.50001, .49999]), np.array([0., np.pi]), np.ones(2)
        self.assertIn("unresolved", average(*args, floor=3e-5))
        result = average(*args, floor=1e-5)
        self.assertAlmostEqual(result["relative_modulus"], 2e-5)
        self.assertAlmostEqual(result["bench_phase_rad"], 0.)
        with self.assertRaises(ValueError):
            average(*args, floor=np.nan)
