from fractions import Fraction as Q
import unittest
import numpy as np

from benchmarks.layer_centers import moment_rows
from benchmarks.layer_width import study


class SecondMoment(unittest.TestCase):
    def test_origin_vertex(self):
        face = np.array([[Q(), Q()], [Q(1), Q()], [Q(), Q(1)], [Q(1), Q(1)]])
        # Integral on the reference triangle of (y²+z²)(1-y-z)².
        # Each term contributes 2!2!/6!.
        rows = moment_rows([[0, 1, 2], [1, 3, 2]], face, (1, 1), radial=True)
        self.assertEqual(rows[0, 0], (Q(1, 12), Q(1, 60), Q(1, 60), Q(1, 90)))

    def test_boundary_and_interior(self):
        self.assertFalse(study(4, False)["feasible"])
        self.assertEqual(study(4, True)["radial"], [Q(1, 5), Q(5, 24)])
        for side in (False, True):
            result = study(8, side)
            a, b = result["radial"]
            self.assertTrue(a < Q(1, 5) < b)
            for rows in result["coefficients"]:
                self.assertTrue(all(0 < Q(value) <= 1 for _, _, value in rows))
