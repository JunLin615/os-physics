import unittest

from mpmath import mp
import numpy as np

from benchmarks.cube_pulse import case
from os_physics import solve
from os_physics._grid_probes import _cascade


class Lag(unittest.TestCase):
    def test_filter_kernel(self):
        ctx = mp.clone()
        ctx.dps = 60
        for x, y in ((1., 1.), (.001, .0010000000001), (1e-12, 1e-12),
                     (1.e-8, 10.), (1., 1.e-9), (10., 2.)):
            gen = ctx.matrix([[-x, 0, x], [y, -y, 0], [0, 0, 0]])
            exact = ctx.expm(gen)
            weights = [float(exact[1, i]) for i in (1, 0, 2)]
            np.testing.assert_allclose(_cascade(x, y), weights, rtol=1e-12, atol=0)

    def test_aliasing(self):
        first = solve(case(1, "exponential", 2, .5e-9))["grid_probes"]["sensor"]
        fine = solve(case(4, "exponential", 2, .5e-9))["grid_probes"]["sensor"]
        self.assertLess(first["indicated_K"][1], 300.0022)
        self.assertGreater(fine["indicated_K"][4], 300.0024)
        for key in ("indicated_rise_K", "indicated_radius_K"):
            np.testing.assert_allclose(first["series"][key], fine["series"][key][::4],
                                       atol=1e-15, rtol=0.)
        self.assertAlmostEqual(first["series"]["indicated_rise_K"][1], .002414671385, places=11)

    def test_ramp(self):
        grid = dict(shape=[1]*3, spacing_m=[1.]*3, generation_W_m3=2.,
                    capacity_J_m3K=1., k_W_mK=1.)
        probe = dict(frame="local", low_m=[0.]*3, high_m=[1.]*3, lag_s=.5)
        data = dict(kind="thermal", grid=grid, initial_K=[300.], times_s=[0., 1.],
                    grid_probes=dict(test=probe))
        self.assertAlmostEqual(solve(data)["grid_probes"]["test"]["indicated_K"][1],
                               301.+np.exp(-2))
        for invalid in (0., -1., True, None):
            probe["lag_s"] = invalid
            with self.assertRaisesRegex(ValueError, "lag_s"):
                solve(data)
