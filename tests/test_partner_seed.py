import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.shoe_partner_seed import compact
from benchmarks.shoe_partner_return import snapshots


class Seed(unittest.TestCase):
    def test_reset_path(self):
        path = Path(__file__).resolve().parents[1]/"benchmarks/data/shoe_partner_reset.json"
        data = json.loads(path.read_text())
        self.assertEqual(data["source_sha256"],
                         "b526982d002ffcef3d50de900b6c0cd917d7380444ee6820fb268e3588da0a99")
        rows = data["corrected"]
        self.assertEqual(compact(rows), rows)
        with self.assertRaises(ValueError):
            compact(rows[1:])
        for r in rows:
            self.assertLess(r["residual_N"][-1], 1e-10)
            x = np.array(r["structure"]["displacement_m"])[r["nodes"]]
            x[:, 1:] += r["yz_m"]
            np.testing.assert_array_equal(x, r["partner"]["shoe_xyz_m"])
        settings = dict(depth=(1, 1), plane=1, plate_plane=1, consistent=False,
                        bins=2, strip_order=1, cuts_m=(), allocation=1)
        T, metric, out, residual, n, history, case = snapshots(rows, settings)
        self.assertEqual(T.shape, (5, 16))
        self.assertAlmostEqual(out, case["refined_J"], delta=1e-15)
        self.assertAlmostEqual(T[-1] @ metric.sum(axis=0), case["work_J"], delta=1e-15)
