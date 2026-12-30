import unittest

import numpy as np

from benchmarks.base_probe_sparse_patch import study, window_bounds
from benchmarks.base_probe_tensor import study as dense


class WindowTail(unittest.TestCase):
    def test_overlap(self):
        windows = np.array([[.1, .3], [.2, .21]])
        starts = np.array([0., .29, .31])
        result = window_bounds(windows, starts, np.array([1., 2., 3.]), 10000., 0., 0.)
        np.testing.assert_allclose(result, [(.02+2*.01)/.2, 1.])

    def test_dense_reference(self):
        for n in (1, 2):
            row = study(n)
            full = dense(n, patch_m=(.02, .02))["patch"]["predicted_m"]
            error = abs(np.subtract(row["corrected_m"][0], full))
            self.assertTrue(np.all(error < row["window_bound_m"][0]))
            self.assertLess(np.max(row["window_bound_m"]), row["remainder_m"])

    def test_mesh_change(self):
        a, b = [study(n, 48) for n in (2, 3)]
        shift = abs(a["corrected_m"][1][1]-b["corrected_m"][1][1])
        self.assertGreater(shift, a["window_bound_m"][1][1]+b["window_bound_m"][1][1])
