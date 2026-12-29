from itertools import combinations
import unittest

import numpy as np

from benchmarks.fixture_common import study
from benchmarks.fixture_flux import _brick, _tetra
from benchmarks.fixture_local import stress_path
from benchmarks.fixture_transfer import SIZE


class StressPath(unittest.TestCase):
    def test_tetrahedral_cuts(self):
        counts = (1, 1, 1)
        xyz = _tetra(counts, 3)[0]
        edges = list(combinations(range(len(xyz)), 2))
        motion = dict(displacement_m=np.zeros_like(xyz), mid_edges=edges,
                      mid_displacement_m=np.zeros((len(edges), 3)))
        # On the unit box, theta = min(x,z) is piecewise linear.
        field = np.minimum(*(xyz/SIZE)[:, [0, 2]].T)
        line = [[0., .75, .5], [1., .75, .5]]*SIZE
        for path in (line, line[::-1]):
            row = stress_path(path, "P1", counts, field, motion)
            self.assertEqual(len(row["segments"]), 3)
            expected = -2.8e6*(3/8-.002/6)
            np.testing.assert_allclose(row["mean_stress_Pa"], expected*np.eye(3), atol=1e-8)
        line[:, 1] = .5*SIZE[1]
        row = stress_path(line, "P1", counts, field, motion)
        self.assertIn("unresolved", row)
        self.assertNotIn("mean_stress_Pa", row)

    def test_brick_oblique(self):
        counts = (2, 1, 1)
        xyz = _brick(counts, 3)[0]
        field = np.prod(xyz/SIZE, axis=1)**2
        motion = dict(displacement_m=np.zeros_like(xyz))
        row = stress_path([np.zeros(3), SIZE], "Q2", counts, field, motion)
        # theta = t^6 along the diagonal, so E(theta)*theta has degree 12.
        expected = -2.8e6*(1/7-.002/13)
        np.testing.assert_allclose(row["mean_stress_Pa"], expected*np.eye(3), atol=1e-8)
        for point in (SIZE, SIZE*2, SIZE*np.nan):
            with self.assertRaises(ValueError):
                stress_path([point, SIZE], "Q2", counts, field, motion)

    def test_plane(self):
        for n in (0, True, 1.5):
            with self.assertRaises(ValueError):
                study(mechanical_plane=n)
        result = study(mechanical_plane=2, path_m=[.018,.00271,.00041,.020,.00271,.00041])
        brick = result["receivers"]["Q2"]
        self.assertLess(brick["interior_error_K"], 1e-12)
        self.assertGreater(result["receivers"]["P1"]["interior_error_K"], .0007)
        self.assertLess(abs(brick["balance_W"]), 1e-11)
        self.assertEqual(len(brick["path"]["segments"]), 2)
