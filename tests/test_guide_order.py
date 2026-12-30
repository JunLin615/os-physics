import unittest

import numpy as np

from benchmarks.guide_order import basis, stiffness, response, study
from benchmarks.guide_plane import end_matrix


class PlaneOrder(unittest.TestCase):
    def test_one_wide_cell(self):
        # Compare the 2x1 piecewise solve separately from the 1x1 p solve.
        data = basis(2)
        h = stiffness(2, data)
        other = end_matrix(1)
        np.testing.assert_allclose(h.sum(), other.sum(), rtol=1e-13)
        for sign in (-1, 1):
            result = response(data, h, sign*3, 0)
            faces = result["history"][-1]["faces"]
            np.testing.assert_allclose([x["force_N"] for x in faces][::sign],
                                       [.5, 0], rtol=0, atol=1e-13)

    def test_rational_enclosures(self):
        for p, low, high in ((3, .8584400, .8589038), (4, .8586572, .8592983)):
            tangent, ramp, pos, neg = study(p)["cases"]
            self.assertLess(tangent["history"][-1]["faces"][0]["force_N"], 1e-13)
            if p == 4:
                self.assertTrue(.0624054 < ramp["history"][-1]["faces"][0]["force_N"] < .0624416)
            for row in (pos, neg):
                self.assertTrue(row["within_target"])
                for face in row["history"][-1]["faces"]:
                    self.assertEqual(face["roots"], 1)
                    self.assertTrue(low < face["force_N"] < high)
