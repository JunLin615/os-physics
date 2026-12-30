import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.shoe_partner_force_bound import LOAD, bounds, study
from benchmarks.shoe_partner_depth import slab_grid
from benchmarks.shoe_solid import case
from os_physics import solid


class ForceBounds(unittest.TestCase):
    def test_load_matrix(self):
        for shoe in (True, False):
            grid = slab_grid(1, shoe, 1)
            x, cells = grid["nodes_m"], grid["tetrahedra"]
            mat = (case(1, 0, 1)["structure"]["materials"] if shoe else
                   [dict(E_Pa=7e9, nu=.25, alpha_per_K=1e-5)])
            for j, t in enumerate(np.eye(6)):
                r = solid.solve(x, cells, mat, [0]*6, list(range(24)), "bench", cell_mean_K=t)
                force = -np.array(r["reaction_N"])[int(shoe)::2]
                reduced = (force[:, 0] if shoe else
                           np.r_[force[:, 0], force[1, 1], force[2, 2], force[3, 2], force[3, 1]])
                col = LOAD[:4, j] if shoe else LOAD[4:, j+6]
                np.testing.assert_allclose(reduced, col, atol=1e-14)
                self.assertAlmostEqual(abs(force).max(), abs(col).max())

    def test_limits(self):
        intervals = np.array([[1., 3.], [2., 3.]])
        self.assertEqual(bounds(intervals, np.array([2., 6.]), .5), [2.5, 4.5])
        self.assertEqual(bounds(intervals, np.array([1., 3.]), .5), [0., 2.5])
        with self.assertRaises(ValueError):
            bounds(intervals, np.zeros(2), -1.)

    def test_forward_and_reverse(self):
        path = Path(__file__).resolve().parents[1]/"benchmarks/data/shoe_partner_reset.json"
        rows = json.loads(path.read_text())["corrected"]
        # Manufactured zero thermal loads with a deliberately loose residual.
        for row in rows:
            row["platen"]["nu"] = .25
            row["cell_means_K"] = [0.]*12
            row["residual_N"] = [1e3]
        r = study(rows, depth=(1, 1), plane=1, plate_plane=1, bins=2, strip_order=1, cuts_m=())
        self.assertLess(r["forward_difference_N"], 1e-14)
        for c, (lo, hi) in zip(r["centre_change_N"], r["load_change_N"]):
            self.assertTrue(lo-1e-14 <= c <= hi+1e-14)
