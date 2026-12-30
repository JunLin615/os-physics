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

    def test_capacity_excess_sensitivity(self):
        from benchmarks.shoe_partner_force_bound import allocation_audit
        from benchmarks.shoe_partner_face import piece_range

        p = dict(nodes=[0, 1, 3], centre=[.5, .3, .2], radius=[.1, .1, 0.])
        flow = dict(centre=p["centre"], radius=[0.]*3)
        q = dict(p, mean=dict(over_capacity=True, excess_fraction=.25, flow_bound=flow))
        r = dict(p, mean=None, centre=[.75, .125, .125], radius=[.01]*3)
        gain = np.zeros((2, 1, 13))
        gain[:, 0, 0] = [2., -1.]
        gain[:, 0, 5] = [-1., 3.]
        result, audit = allocation_audit([(0, 2., q), (0, 1., r)], 2, gain, .5)
        old = piece_range([(0, 2., dict(p, mean=flow)), (0, 1., r)], 2, gain[:, :, -9:], weighted=True)
        np.testing.assert_allclose(old, result)
        self.assertEqual(audit["counts"], {"crease": 1, "missing": 1})
        self.assertEqual(audit["over_capacity"], 1)
        self.assertEqual(audit["excess_J"], [1.])
        self.assertEqual(audit["excess_effect_N"], [1.5, 2.])
        np.testing.assert_allclose(np.sum(list(audit["width_N"].values()), axis=0),
                                   result[:, 1]-result[:, 0])
