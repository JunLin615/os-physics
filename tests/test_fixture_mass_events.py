import unittest

import numpy as np
from scipy.sparse import eye

from benchmarks.fixture_events import consistent, crossings


class MassEvents(unittest.TestCase):
    def test_single_tetrahedron_difference_mode(self):
        cells = np.arange(4).reshape(1, 4)
        args = (eye(4, format="csr"), np.ones(4), np.ones(4), [2, 3],
                np.array([-1., 3., 0., 0.]), np.array([0, 1]), 1., 100)
        # Free difference eigenvector has heat capacity .2 instead of 1.
        for mesh, time in ((None, np.log(2.)), (cells, .2*np.log(2.))):
            row = crossings(*args, cells=mesh)
            self.assertFalse(row["unresolved"])
            event, = row["isolated"]
            self.assertEqual(event["node"], 0)
            self.assertLess(event["start_s"], time)
            self.assertGreater(event["end_s"], time)

    def test_shared_vertices(self):
        cells = np.array([[0, 1, 2, 3], [1, 2, 3, 4]])
        capacity = np.bincount(cells.ravel())*2.
        matrix = consistent(cells, capacity)
        self.assertAlmostEqual(matrix[1, 3], .8)
        np.testing.assert_allclose(matrix.sum(axis=1).A1, capacity)
        with self.assertRaises(ValueError):
            consistent(cells, np.ones(5))
