import unittest
from fractions import Fraction as Q

import numpy as np

from benchmarks.guide_pixel_feedback import study, system, L, W, E, F
from benchmarks.guide_ritz_errors import reference


class Feedback(unittest.TestCase):
    def test_restricted_cubic(self):
        A, load = reference(L, W, E)
        ids = [16, 17, 20, 21]
        model = system(4, 1, 0)
        np.testing.assert_array_equal(A[np.ix_(ids, ids)], model["stiffness_N_m"])
        np.testing.assert_array_equal(F*load[[0, 1, 4, 5]], model["load_N"])
        r = study(4, 1, 0)
        self.assertEqual(r["reactions"][0]["tangent"], 16)
        self.assertEqual(r["base_N"], F)

    def test_feedback(self):
        result = study(16, 1, 1)
        self.assertEqual(len(result["iterations"][0]["loaded"]), 128)
        self.assertEqual(len(result["iterations"][0]["changes"]), 16)
        self.assertEqual(result["reactions"][0]["loaded"], 112)
        self.assertEqual(result["reactions"][0]["force_N"], Q(21, 2299))
        self.assertEqual(result["defect_N"], 0)

    def test_opposite_faces(self):
        a, b = (study(8, 0, s) for s in (16, -16))
        self.assertEqual(a["reactions"], b["reactions"][::-1])
        self.assertEqual(a["solution_m"], tuple(-x for x in b["solution_m"]))
        self.assertGreater(a["reactions"][0]["force_N"], 0)
        self.assertEqual(a["base_N"], 0)
