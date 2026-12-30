import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.shoe_partner_return import forward
from benchmarks.shoe_partner_sheet_bounds import sensitivity, study


class SheetBounds(unittest.TestCase):
    def test_reverse_vs_each_forward_impulse(self):
        K = np.array([[3., -2., -1.], [-2., 2., 0.], [-1., 0., 1.]])
        ids = np.array([2, 0])
        contact = [g*np.array([[1., -1.], [-1., 1.]]) for g in (1., .5, 2.)]
        weights = np.array([[1., .5, -1.], [-.1, .2, .5]])
        for C in (np.array([1., 2., 3.]), np.eye(3)+1.):
            gain = sensitivity(weights, C, K, ids, contact, .2)
            for q in np.eye(6).reshape(6, 3, 2):
                T = forward(C, K, ids, q, contact, 1, .2)[0]
                np.testing.assert_allclose((gain*q).sum(axis=(1, 2)), weights @ T[-1], atol=1e-14)

    def test_common_piece_contrast(self):
        path = Path(__file__).resolve().parents[1]/"benchmarks/data/shoe_partner_reset.json"
        rows = json.loads(path.read_text())["corrected"]
        for plane in (1, 2):
            r = study(rows, depth=(1, 2), plane=1, plate_plane=plane, bins=2,
                      strip_order=1, cuts_m=())
            for value, (lo, hi) in zip(r["centre_N"], r["ranges_N"]):
                self.assertLessEqual(lo, value+1e-14)
                self.assertGreaterEqual(hi, value-1e-14)
            self.assertGreaterEqual(r["nonnegative_floor_N"], r["signed_floor_N"])
            np.testing.assert_allclose(r["forward_difference_N"], 0., atol=1e-14)
