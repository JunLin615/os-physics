import unittest

import numpy as np

from benchmarks.base_probe_wave_side import POINT, SIZE, bound, mesh, strip, study


class SidePulse(unittest.TestCase):
    def test_constant_affine_and_kink(self):
        grid = mesh([3, 2, 2], list(SIZE), "bench")
        xyz = np.asarray(grid["nodes_m"])[grid["node_sets"]["x+"]]
        w = strip(grid, .09, .004)
        self.assertGreaterEqual(min(w), 0.)
        self.assertAlmostEqual(w.sum(), 1.)
        np.testing.assert_allclose(w @ xyz, [*POINT[:2], .09], rtol=0., atol=1.e-15)
        self.assertAlmostEqual(w @ abs(xyz[:, 2]-.09), .002)

    def test_causal_null_and_timing_domain(self):
        first, limit, ceiling = bound(.001, .004)
        self.assertLess(first, .0032915)
        self.assertGreater(limit, .00335)
        self.assertEqual(ceiling[0], 0.)
        self.assertTrue(1.58e-16 < ceiling[1] < 1.59e-16)
        for r, ref in [(.001, .008), (.001, .006), (.002, .001)]:
            with self.assertRaises(ValueError):
                bound(r, ref)

    def test_signed_contrast(self):
        result = study(6)
        self.assertGreater(result["error_floor_m"][0][0], 1.e-10)
        self.assertLessEqual(result["pair_error_floor_m"][0],
                             max(abs(result[name][0]) for name in ("narrow_m", "broad_m")))
