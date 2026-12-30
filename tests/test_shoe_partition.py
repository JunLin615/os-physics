import unittest

import numpy as np

from benchmarks.shoe_partition import compare
from benchmarks.shoe_stroke_history import centroids, projection


class Partition(unittest.TestCase):
    def test_projection(self):
        # Adjacent triangles share an edge. Verify totals and both moments
        # against coordinates evaluated at each material quadrature point.
        faces = np.array([[0, 1, 2], [2, 3, 0]])
        xyz = np.array([[0., 0., 0.], [0., 2., 0.], [0., 2., 1.],
                        [0., 0., 1.], [1., 0., 0.]])
        for level in (0, 1, 3):
            points, area = centroids(xyz, faces, xyz.T, level)
            sample = area*(1+points[1]+2*points[2])
            node = projection(5, faces, level)(sample)
            self.assertTrue(np.all(node >= 0))
            self.assertEqual(node[-1], 0.)
            self.assertAlmostEqual(node.sum(), 6.)
            np.testing.assert_allclose(node@xyz, points@sample)

    def test_correction(self):
        trial, = compare(divisions=1, level=1, samples=[1])["trials"]
        self.assertLess(abs(trial["projection_error_J"]), 1e-18)
        zero, half, full = trial["corrections"]
        self.assertEqual(zero["deposited_J"], 0.)
        self.assertEqual(zero["delta_end_range_K"], [0., 0.])
        self.assertAlmostEqual(2*half["deposited_J"], full["deposited_J"], delta=1e-18)
        self.assertGreater(full["deposited_J"], 0.)
        self.assertGreater(full["delta_end_range_K"][1], 0.)
        self.assertLessEqual(full["delta_hot_s"][0], full["delta_hot_s"][1])

    def test_uncertain_and_invalid(self):
        trial, = compare(divisions=1, samples=[1], shares=[1.], rtol=0.)["trials"]
        for run in trial["corrections"]:
            self.assertIn("unresolved", run)
            self.assertNotIn("delta_hot_s", run)
        with self.assertRaises(ValueError):
            compare(shares=[1.01])
