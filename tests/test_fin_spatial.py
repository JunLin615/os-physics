import unittest

import numpy as np

from benchmarks.fin_spatial import compare, spectral
from os_physics.fin import solve


class Spatial(unittest.TestCase):
    def test_changing_slopes(self):
        t = np.array([0., .2, .41, .8, 2., 3., 6.])
        a = np.array([.2, .1, 1., -2., 3., -4., .3])
        ref = solve(t, a, 1., .25, .4, .25, 0., 0., image_pairs=14)
        for n in (1, 2, 4, 16):
            result, tail = spectral(t, a, 1., .25, .4, .25, n)
            self.assertLess(max(abs(result-ref["boundary_rise_K"])), tail+2e-13)
        self.assertLess(tail, 1e-20)

    def test_sparse_centisecond_clock(self):
        t = np.array([0., .2, .41, .8, 2., 3., 6., 100., 800.])
        audit = compare(t, np.sin(t))
        self.assertLess(audit["series_tail_K"], 1e-11)
        self.assertLess(audit["max_change_K"], 1e-10)

    def test_budget_columns_from_space(self):
        from benchmarks.fin_memory import cover
        t = np.arange(40.)/5
        a = 10*np.sin(t)
        runs = [(t, a, a/2), (t, a-.1, -.1+a/3)]
        opts = dict(cells=3, k_range=(12., 18.), loss=(.9, 1.1), dual=True)
        grid = cover(runs, **opts, spatial_modes=384)
        direct = cover(runs, **opts)
        self.assertLess(max(grid["series_tail_K"]), 1e-16)
        self.assertGreater(grid["min_dual_K"], .2)
        self.assertAlmostEqual(grid["min_dual_K"], direct["min_dual_K"], places=8)
        coarse = cover(runs, **opts, spatial_modes=1)
        self.assertLess(coarse["min_dual_K"], grid["min_dual_K"])

    def test_off_grid_spatial_inputs(self):
        from benchmarks.fin_memory import cover
        t = np.array([0., .214, .391, 1.001, 20.])
        run = (t, np.zeros_like(t), np.zeros_like(t))
        self.assertEqual(cover([run]*2, cells=2, spatial_modes=16)["min_floor_K"], 0.)
