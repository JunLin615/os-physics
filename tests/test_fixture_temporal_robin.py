import unittest

import numpy as np

from benchmarks.fixture_impulse_heat import moving_robin, temporal_robin
from benchmarks.fixture_transfer import SIZE, mesh


class Temporal(unittest.TestCase):
    x, y = np.meshgrid(np.linspace(0, 1, 3), np.linspace(0, 1, 5), indexing="ij")
    ones = np.ones_like(x)
    scale = .4*1.e3*SIZE[0]*SIZE[1]/10
    counts = (20, 4, 1)

    def test_unseen_by_gauss(self):
        args = -3*self.ones, -3*self.ones, 16*self.ones, 1., self.counts, 2
        a, b = moving_robin(*args)
        self.assertEqual(a.nnz+b.nnz, 0)
        a, b = temporal_robin(*args)
        self.assertAlmostEqual(a.sum()/self.scale, 1/6)
        self.assertAlmostEqual(b.sum()/self.scale, 1/6)

    def test_moving_front(self):
        # For p=x-t, integrate positive pressure from zero to x at each site.
        a, b = temporal_robin(self.x, self.x-1., -self.ones, 1., self.counts, 4)
        self.assertAlmostEqual(a.sum()/self.scale, 1/8)
        self.assertAlmostEqual(b.sum()/self.scale, 1/24)
        coords = np.asarray(mesh(self.counts, SIZE, "bench")["nodes_m"])
        theta = (coords[:, 0]-.018)/.002
        self.assertAlmostEqual((b @ theta).sum()/self.scale, 1/30)
        self.assertAlmostEqual((a @ theta).sum()/self.scale, 1/8-1/30)
        with self.assertRaises(ValueError):
            temporal_robin(self.x, self.x-1., -self.ones, 1., self.counts, 1)

    def test_low_spatial_order_exposed(self):
        from benchmarks.fixture_live import study, transient
        source = study("P1", trilinear=True, depth=0, include_temperature=True)
        run = transient(source, 1, 6.e-6, density=2700., heat_depth=5, heat_space_order=4)
        self.assertEqual(run["outside_heat_steps"], [1])
        self.assertLess(run["history"][1]["heat_difference_J"][1], 0.)
        self.assertLess(run["history"][1]["residual_W"], 1.e-10)
