"""Cubic B-spline and Lagrange descriptions of the same C0 trace."""
import unittest

import numpy as np

from benchmarks.base_probe_aperture_knots import basis, thickness, tip
from benchmarks.base_probe_cubic import tip as nodal
from benchmarks.bow_piecewise import line


class Knots(unittest.TestCase):
    def test_repeated(self):
        spline = basis([50]*3)
        transform = spline(np.linspace(0., 100., 7))
        _, weights, values, derivatives = line(2, .1, 3, 3)
        v, d, w = thickness(spline)
        np.testing.assert_allclose(values @ transform, v, rtol=0, atol=2e-15)
        np.testing.assert_allclose(derivatives @ transform, d, rtol=0, atol=2e-13)
        np.testing.assert_allclose(weights*.1, w, rtol=0, atol=1e-17)
        for z in (42., 49., 50., 51., 70.):
            for width in (0, 4):
                params = [0., .8, .6], (89., z), width
                row = nodal(2, 3, *params).reshape(-1, 7) @ transform
                np.testing.assert_allclose(row.ravel(), tip(spline, *params), rtol=0, atol=5e-15)

    def test_polynomial(self):
        for knots in ([25, 50, 50], [50, 50, 75], [25, 50, 75], [42, 50, 58]):
            spline = basis(knots)
            # Greville abscissae reproduce the exact physical z coordinate.
            z = np.array([spline.t[i+1:i+4].mean() for i in range(7)])/1000
            v, d, w = thickness(spline)
            np.testing.assert_allclose(d @ z, 1., atol=1e-14, rtol=0.)
            self.assertAlmostEqual(w @ (v @ z)**2, .1**3/3, places=15)
        with self.assertRaises(ValueError):
            basis([50, 25, 75])

    def test_seam(self):
        from benchmarks.base_probe_aperture_knots import crossings
        pieces = [dict(possible_mm=[-2.5, -2], left_pm=[-2, -1], right_pm=[-1, 1],
                       root_slope_pm_mm=[1, 2]),
                  dict(possible_mm=[-2, -.5], left_pm=[-1, 1], right_pm=[1, 2],
                       root_slope_pm_mm=[.5, 1])]
        item, = crossings(pieces)
        self.assertTrue(item["unique"])
        self.assertEqual(item["possible_mm"], [-2.5, -.5])
        pieces[1]["root_slope_pm_mm"] = [-.1, .5]
        self.assertFalse(crossings(pieces)[0]["unique"])
