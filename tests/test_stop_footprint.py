from itertools import product
import unittest

import numpy as np

from benchmarks.stop_footprint import traction


class Footprint(unittest.TestCase):
    def test_corner_centroids(self):
        nodes = np.array([[.02, y, z] for y, z in product([0., .01], repeat=2)])
        for faces in ([[0, 1, 3], [0, 3, 2]], [[0, 1, 2], [1, 2, 3]]):
            for y, z in product((0, 1), repeat=2):
                f = traction(nodes, faces, (y, z), .5)
                self.assertGreater(np.min(f[:, 0]), 0.)
                np.testing.assert_allclose(f.sum(axis=0), [.5, 0., 0.], rtol=1e-14)
                moment = np.cross(nodes, f).sum(axis=0)
                np.testing.assert_allclose(moment, [0., (1+z)/600, -(1+y)/600], rtol=1e-14)
