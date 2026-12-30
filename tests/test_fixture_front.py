import unittest

import numpy as np

from benchmarks.fixture_impulse_heat import temporal_robin
from benchmarks.fixture_transfer import SIZE, mesh


class Front(unittest.TestCase):
    x, y = np.meshgrid(np.linspace(0, 1, 3), np.linspace(0, 1, 5), indexing="ij")
    scale = .4*1.e3*SIZE[0]*SIZE[1]/10
    counts = (10, 2, 1)

    def test_undetected_patch(self):
        radius = .025
        grid = radius**2-(self.x-.23)**2-(self.y-.17)**2
        self.assertLess(grid.max(), 0.)
        args = grid, grid, self.x*0., 1., self.counts, 3
        coarse = temporal_robin(*args)
        self.assertEqual(sum(m.nnz for m in coarse), 0)
        exact = self.scale*np.pi*radius**4/2
        for matrix in temporal_robin(*args, depth=6):
            self.assertAlmostEqual(matrix.sum()/exact, .5, delta=.002)

    def test_area_and_first_moment(self):
        # p = x-y integrates to 1/6 on the compressed triangle.
        grid = self.x-self.y
        for matrix in temporal_robin(grid, grid, self.x*0., 1., self.counts, 4, depth=6):
            self.assertAlmostEqual(matrix.sum()/self.scale, 1/12, delta=1.e-6)
            coords = np.asarray(mesh(self.counts, SIZE, "bench")["nodes_m"])
            x = (coords[:, 0]-.018)/.002
            self.assertAlmostEqual((matrix @ x).sum()/self.scale, 1/16, delta=1.e-6)
        with self.assertRaises(ValueError):
            temporal_robin(grid, grid, self.x*0., 1., self.counts, 4, depth=-1)
