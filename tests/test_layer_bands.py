import unittest

import numpy as np

from benchmarks.layer_bands import study
from benchmarks.layer_crossing import crossing_case
from os_physics import solve
from os_physics._thermal_extrema import _refine


class Refine(unittest.TestCase):
    def test_opposed(self):
        field = np.zeros((1, 4, 6))
        field[0, :, 0] = [1., 1., -1., -1.]
        for kind in ("strain", "tensor"):
            bounds, _ = _refine(field, np.ones((1, 4)), 1., .5, kind, 9)
            np.testing.assert_allclose(bounds[0], 10/32, atol=1e-14, rtol=0)

    def test_orthogonal(self):
        field = np.zeros((1, 4, 6))
        field[0, :2, 3] = field[0, 2:, 4] = 1.
        # T~Beta(2,2), score=hypot(T,1-T). Integrate the two outer tails.
        x = (1-np.sqrt(2*.75**2-1))/2
        exact = 2*x*x*(3-2*x)
        prev = (0., 1.)
        for depth in (0, 3, 6, 9):
            bounds, count = _refine(field, np.ones((1, 4)), 1., .25, "strain", depth)
            lo, hi = bounds[0]
            self.assertTrue(prev[0] <= lo <= exact <= hi <= prev[1])
            self.assertLessEqual(count, 2**(depth+1)-1)
            prev = lo, hi
        self.assertLess(hi-lo, .1)

    def test_heated(self):
        initial, refined = study(3, 0), study(3, 6)
        for key in initial:
            a, b = initial[key]["volume_m3"]
            c, d = refined[key]["volume_m3"]
            self.assertTrue(a <= c <= d < b)
            self.assertGreater(refined[key]["evaluated"], 0)

    def test_depth(self):
        model, _ = crossing_case(3, False)
        for depth in (-1, 1.5, True):
            with self.assertRaisesRegex(ValueError, "peak_bisections"):
                solve(dict(model, peak_bisections=depth))
        model.pop("peak_band_Pa")
        with self.assertRaisesRegex(ValueError, "peak_bisections"):
            solve(dict(model, peak_bisections=2))
