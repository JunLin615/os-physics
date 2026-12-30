from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_local_fit import rational, replay, solve, study
from os_physics.base_probe_patch import cross


class LocalFit(unittest.TestCase):
    def test_uniform_left_half(self):
        points = rational(np.array([[[0, 0], [1, 0], [1, 1]], [[0, 0], [1, 1], [0, 1]]]))
        fields = np.full((2, 3, 3), Q(0), object)
        fields[:, :, 0] = points[:, :, 0]
        result = solve(np.array([Q(1, 2)]*2), points, fields, Q(0), 3, cap=2)
        for row in result["history"]:
            self.assertLessEqual(row["lower_nm"], .25)
            self.assertGreaterEqual(row["upper_nm"], .25)
        self.assertAlmostEqual(row["upper_nm"], .25)
        total = moment = Q(0)
        for piece in result["witness"]:
            w = Q(piece["mass"])
            poly = rational(np.array(piece["corners_mm"]))
            self.assertLessEqual(w, cross(*poly))
            total += w
            moment += w*sum(poly[:, 0])/3
        self.assertEqual(total, 1)
        self.assertEqual(replay(points, fields, result["witness"], Q(0), 2), row["upper_nm"])
        repeated = dict(mass="1/2", corners_mm=points[0].astype(str).tolist())
        with self.assertRaisesRegex(ValueError, "overlapping"):
            replay(points, fields, [repeated]*2, Q(0), 2)
        self.assertLessEqual(moment, Q(row["upper_nm"]))

    def test_bad_coverage(self):
        with self.assertRaises(ValueError):
            study(z_um=90000)
        with self.assertRaises(ValueError):
            study(levels=-1)
