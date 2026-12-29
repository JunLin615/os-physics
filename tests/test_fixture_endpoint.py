import unittest

import numpy as np

from benchmarks.fixture_flux import _tetra
from benchmarks.fixture_local import stress_path
from benchmarks.fixture_transfer import SIZE


class Endpoint(unittest.TestCase):
    def test_decimal_boundary(self):
        counts = (30, 6, 2)
        xyz = _tetra(counts, 3)[0]
        from os_physics.mesh import solve
        from itertools import combinations
        cells = solve(list(counts), SIZE, "bench")["tetrahedra"]
        edges = sorted({tuple(sorted(pair)) for cell in cells for pair in combinations(cell, 2)})
        motion = dict(displacement_m=np.zeros_like(xyz), mid_edges=edges,
                      mid_displacement_m=np.zeros((len(edges), 3)), trilinear=True)
        a, b = [.018, .00271, .00041], [.020, .00271, .00041]
        field = xyz[:, 0]/SIZE[0]
        for line in ([a, b], [b, a]):
            row = stress_path(line, "P1", counts, field, motion)
            self.assertEqual(len(row["segments"]), 9)
            expected = -2.8e6*(.95-.002*(1+.9+.81)/3)
            self.assertAlmostEqual(row["mean_stress_Pa"][2][2], expected)
        # A genuine crossing close to the endpoint must remain.
        a[0] -= 1e-9
        row = stress_path([a, b], "P1", counts, field, motion)
        self.assertEqual(len(row["segments"]), 10)
