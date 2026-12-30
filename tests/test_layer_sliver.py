from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.layer_sliver import determinant, study


class Overlay(unittest.TestCase):
    def test_degeneracy_and_nearby_positive_volume(self):
        matrix = np.eye(4)
        matrix[3] = matrix[0]
        self.assertEqual(determinant(matrix), 0)
        matrix[3, 3] = 2.**-80
        self.assertEqual(determinant(matrix), Q(1, 2**80))
        self.assertEqual(determinant(matrix[::-1]), Q(1, 2**80))
        self.assertEqual(determinant(matrix[[1, 0, 2, 3]]), -Q(1, 2**80))

    def test_coverage(self):
        report = study()
        self.assertEqual(report["coverage_m3"], report["target_m3"])
        row = report["cells"][8]
        self.assertEqual(len(row["rational"]), 6)
        self.assertEqual(len(row["frozen"]), 6)
        for piece in row["floating"]:
            if piece["local"][0] == piece["local"][-1]:
                self.assertEqual(piece["determinant"], 0)

    def test_repeated_local_vertices(self):
        from os_physics.thermal_overlap import _fraction
        # Frozen floating leaf, target 3, source 8, zero-based leaf 4.
        local = np.array([[0., .5000000000000002, 0., .49999999999999983],
                          [.19999999999999998, .6000000000000002, 0., .19999999999999984],
                          [.5000000000000002, 0., .49999999999999983, 0.],
                          [0., .5000000000000002, 0., .49999999999999983]])
        self.assertEqual(determinant(local), 0)
        self.assertEqual(_fraction(local), 0)
        thin = np.eye(4)
        thin[0] = [2.**-80, 0., 0., 1.]
        self.assertGreater(_fraction(thin), 0)
        self.assertAlmostEqual(_fraction(thin)/float(determinant(thin)), 1.)

    def test_surviving_overlay(self):
        from benchmarks.layer_axes import capture
        self.assertEqual(len(capture(3)[3]["active"]), 13)

    def test_distinct_coplanar_and_thin(self):
        from benchmarks.leaf_volume import rectangles
        from os_physics.thermal_overlap import _fraction
        cases = list(rectangles())
        self.assertEqual(len(cases), 42)
        for flat, thin in cases:
            self.assertEqual(len(set(map(tuple, flat))), 4)
            self.assertEqual(determinant(flat), 0)
            self.assertEqual(_fraction(flat), 0)
            exact = abs(determinant(thin))
            self.assertGreater(exact, 0)
            self.assertEqual(sum(map(Q, thin[3])), 1)
            self.assertEqual(_fraction(thin), float(exact))

    def test_dense_and_subnormal(self):
        from os_physics.thermal_overlap import _fraction
        rng = np.random.default_rng(814)
        for local in rng.dirichlet(np.ones(4), size=(40, 4)):
            self.assertEqual(_fraction(local), float(abs(determinant(local))))
        thin = np.eye(4)
        thin[0] = [2.**-1074, 0., 0., 1.]
        self.assertEqual(_fraction(thin), 2.**-1074)
