import unittest

from benchmarks.panel_lag_axes import axes, patch, refine
from benchmarks.panel_layer_strip import _radius, _strip_weights, layer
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

    def test_shared_reference(self):
        d = refine(32, 20, 8, .33, .477, 6, 512, 128)
        self.assertLess(d["parseval_radius_K"], d["witness"]["trials"][0]["radius_K"])
        for i, row in enumerate(d["changes"]):
            lo, hi = row["absolute_error_change_K"]
            for f in (-1., -.2, 0., .5, 1.):
                def err(j):
                    return abs(d["grids"][j]["trials"][i]["difference_K"]+f*d["parseval_radius_K"])
                self.assertLessEqual(lo-1e-15, err(-1)-err(0))
                self.assertLessEqual(err(-1)-err(0), hi+1e-15)

    def test_layer_tail(self):
        for n in (31, 32):
            _, weights = _strip_weights(n)
            for a, b in ((0., .1), (.2, .3)):
                old = layer(.1, a, b, 512, n)
                new = _radius(a, b, 512, n, weights, parseval=True)
                if a:
                    self.assertLess(new, old["radius_K"])
                else:
                    self.assertEqual(new, old["radius_K"])
                ref = layer(.1, a, b, 1024, 256)
                self.assertLess(abs(old["rise_K"]-ref["rise_K"]), new+ref["radius_K"])
