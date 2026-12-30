from itertools import combinations
import unittest

import numpy as np

from benchmarks.fixture_mac import prolong
from benchmarks.fixture_transfer import SIZE, mesh, reverse_layers


def fields(counts, reverse):
    model = mesh(counts, SIZE, "bench")
    cells = np.asarray(model["tetrahedra"])
    if reverse:
        cells = reverse_layers(counts)[cells]
    edges = np.asarray(sorted({tuple(sorted(e)) for c in cells for e in combinations(c, 2)}))
    xyz = np.asarray(model["nodes_m"])
    x, y, z = (np.vstack([xyz, xyz[edges].mean(axis=1)])/SIZE).T
    u = np.column_stack([x*y+z*z, y*z+x*x, z*x+y*y]).reshape(-1, 1)
    return dict(nodes=xyz, edges=edges, counts=counts, reverse_z=reverse, vectors=u)


class Nested(unittest.TestCase):
    def test_quadratic_fields(self):
        for reverse in (False, True):
            coarse = fields((2, 1, 1), reverse)
            fine = fields((4, 2, 2), reverse)
            np.testing.assert_allclose(prolong(coarse, fine), fine["vectors"], atol=1.e-13)
            with self.assertRaises(ValueError):
                prolong(coarse, fields((4, 2, 2), not reverse))
            with self.assertRaises(ValueError):
                prolong(coarse, fields((4, 2, 1), reverse))
