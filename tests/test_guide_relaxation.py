from fractions import Fraction as Q
import unittest

from benchmarks.guide_pixel_feedback import study as restricted, F
from benchmarks.guide_relaxation import study


class Relaxation(unittest.TestCase):
    def test_restricted_history(self):
        for a, b in ((1, 0), (1, 1), (0, 16)):
            direct = restricted(4, a, b)
            result = study(4, a, b, 1, 0)
            self.assertEqual(direct, {k: result[k] for k in direct})

    def test_uniform(self):
        for i, j in ((1, 1), (2, 1), (2, 2)):
            result = study(4, 1, 0, i, j)
            self.assertEqual(result["base_N"], F)
            self.assertEqual(result["reactions"][0]["tangent"], 16)
            self.assertEqual(result["reactions"][1]["loaded"], 0)

    def test_reversal(self):
        a, b = (study(4, 0, s, 2, 2) for s in (16, -16))
        self.assertEqual(a["coordinates"], 54)
        self.assertEqual(a["solution_m"], tuple(-x for x in b["solution_m"]))
        self.assertEqual(a["reactions"], b["reactions"][::-1])
        self.assertEqual(a["reactions"][0]["force_N"], Q(109, 124))

    def test_cubic_load(self):
        from benchmarks.guide_relaxation import system
        from benchmarks.guide_ritz_errors import _grams
        import numpy as np

        gram = _grams(Q(1))[0][0]
        _, data = system(2, 1, 1, 3, 0)
        expected = F*np.outer(2*gram[1], gram[0]+gram[1])
        np.testing.assert_array_equal(data["load_N"], expected.ravel())
        self.assertTrue(study(2, 1, 1, 3, 0)["verified"])

    def test_quartic_gram(self):
        from benchmarks.guide_ritz_errors import _grams
        import numpy as np
        old, new = _grams(Q(1)), _grams(Q(1), 4)
        for i in range(2):
            for j in range(2):
                np.testing.assert_array_equal(old[i][j], new[i][j][:4, :4])
        # P4-P2 has zero moment against linear polynomials and
        # squared norm 1/9+1/5 on the unit interval.
        self.assertEqual(new[0][0][4, 4], Q(14, 45))
        self.assertEqual(new[0][0][4, 0], 0)
        self.assertEqual(new[0][0][4, 1], 0)
        self.assertEqual(new[1][1][4, 4], 28)

    def test_quartic_trace(self):
        from benchmarks.guide_relaxation import system
        from os_physics.guide_face import face
        count, data = system(3, 1, 1, 4, 0)
        self.assertEqual(count, 100)
        end = [[Q(0)]*5 for _ in range(5)]
        end[4][4] = Q(1)
        means = face(1, 1, 3, end, nx=1, ny=0)[0]
        self.assertEqual([x for row in means for x in row],
                         [row[-1] for row in data["normals"][:9]])
