import unittest

import numpy as np

from benchmarks.layer_spatial import model_for
from benchmarks.layer_paired_work import fields, loads


class ClampNormal(unittest.TestCase):
    def test_nested(self):
        previous = None
        for level in range(4):
            model, grid = model_for(6, 8, True, clamp_splits=level)
            x = np.array(grid["nodes_m"])
            axes = np.unique(x[:, 0])
            if previous is not None:
                np.testing.assert_array_equal(np.delete(axes, 1), previous)
                self.assertEqual(axes[1]*2, previous[1])
            previous = axes
            cells = x[grid["tetrahedra"], 0]
            self.assertFalse(((cells.min(1) < .01) & (cells.max(1) > .01)).any())
            np.testing.assert_array_equal(model["mechanics"]["material_ids"], cells.max(1) > .01)
            self.assertEqual(len(model["stress_points"]), 8*8*24)

    def test_resultant(self):
        x, faces, solid = fields(2, 1, hot=False, clamp_splits=2)
        direct, work = loads(x, faces, solid)
        # The applied end force (+700 N) cancels the body force (-700 N).
        for row in (direct, work):
            self.assertAlmostEqual(float(sum(row.values())), 0., places=7)

    def test_invalid(self):
        for level in (-1, 4, True, 1.5):
            with self.assertRaises(ValueError):
                model_for(2, 1, True, clamp_splits=level)
