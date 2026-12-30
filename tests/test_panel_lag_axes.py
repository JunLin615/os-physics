import unittest

from benchmarks.panel_lag_axes import axes, patch
from benchmarks.panel_lag_grid import compare


class LagAxes(unittest.TestCase):
    def test_fft_vs_tridiagonal(self):
        points = [dict(fast_s=.0025, slow_s=.0045*s, slow_scale=s, sign=0, rise_K=.2, radius_K=.1)
                  for s in (.99, 1.01)]
        for outer in (0., .31, 1.):
            w = dict(depth_m=.01/5, outer_weight=outer, trials=points, limit_K=.2)
            data = patch(w, 30, 20, 5)
            for grid in data["grids"]:
                ref = compare(w, grid["nx"], grid["ny"], 5)
                for a, b in zip(ref["trials"], grid["trials"], strict=True):
                    self.assertAlmostEqual(a["rise_K"], b["rise_K"], delta=1e-12)
            for r in data["changes"]:
                self.assertAlmostEqual(r["axial_K"]+r["transverse_K"]+r["mixed_K"], r["both_K"])

    def test_require_corresponding_grids(self):
        for x, y in ((15, 20), (20, 30)):
            with self.assertRaises(ValueError):
                axes(x, y, 5, .75)
        self.assertIn("unresolved", patch(dict(unresolved="empty"), 30, 20, 5))
