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
