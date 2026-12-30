import unittest

import numpy as np

from benchmarks.shoe_partner_depth import slab_grid
from benchmarks.shoe_partner_path_bound import full_load, force_range
from benchmarks.shoe_solid import case
from os_physics import solid


class PathBound(unittest.TestCase):
    def test_signed_free_components(self):
        expected = full_load()
        for shoe in (True, False):
            grid = slab_grid(1, shoe, 1)
            material = (case(1, 0, 1)["structure"]["materials"] if shoe else
                        [dict(E_Pa=7e9, nu=.25, alpha_per_K=1e-5)])
            for i, t in enumerate(np.eye(6)):
                r = solid.solve(grid["nodes_m"], grid["tetrahedra"], material,
                                [0]*6, list(range(24)), "bench", cell_mean_K=t)
                load = -np.array(r["reaction_N"])[int(shoe)::2].ravel()
                vector = np.r_[load, np.zeros(12)] if shoe else np.r_[np.zeros(12), load]
                np.testing.assert_allclose(expected[:, i if shoe else i+6], vector, atol=1e-14)

    def test_interval_signs(self):
        self.assertEqual(force_range([[-2., -1.], [-4., 5.], [.5, 2.]]), [1., 5.])
        self.assertEqual(force_range([[-5., 2.], [2., 4.]]), [2., 5.])
        self.assertEqual(force_range([[-1., 3.], [-8., 0.]]), [0., 8.])

    def test_small_signed_replay(self):
        import json
        from pathlib import Path
        from unittest.mock import patch
        from benchmarks.shoe_partner_path_bound import study

        path = Path(__file__).resolve().parents[1]/"benchmarks/data/shoe_partner_reset.json"
        rows = json.loads(path.read_text())["corrected"]
        for r in rows:
            r["cell_means_K"] = [0.]*12
            r["platen"]["nu"] = .25
        static = np.arange(24)*1e-4

        def mechanics(history, phase, means):
            return static-means @ full_load().T

        with patch("benchmarks.shoe_partner_path_bound.fixed", side_effect=mechanics):
            settings = dict(depth=(1, 1), bins=2, plane=1, plate_plane=1, allocation=1, strip_order=1)
            coarse = study(rows, cuts_m=(), **settings)
            r = study(rows, **settings)
        # With one point per unsplit triangle no sliding heat is sampled.
        np.testing.assert_array_equal(coarse["history"][-1]["norm_N"], [static.max()]*2)
        self.assertLess(max(h["forward_difference_N"] for h in r["history"]), 1e-13)
        np.testing.assert_array_equal(r["history"][0]["norm_N"], [static.max()]*2)
        self.assertGreater(r["history"][-1]["norm_N"][1], r["history"][-1]["norm_N"][0])
