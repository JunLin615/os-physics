import unittest

import numpy as np

from benchmarks.base_probe_sparse_defect import estimate
from benchmarks.base_probe_sparse_patch import study
from benchmarks.base_probe_tensor import study as dense


class SparseDefect(unittest.TestCase):
    def test_dense_comparison(self):
        for n, count in [(1, 9), (2, 128)]:
            actual = dense(n, patch_m=(.02, .02))["patch"]["predicted_m"]
            result = study(n, count, offsets=(0.,), defect=True)
            err = abs(np.subtract(result["corrected_m"][0], actual))
            self.assertTrue(np.all(err < result["defect"]["total_m"]))

    def test_defective_basis_and_particular(self):
        M = np.eye(2)
        K = np.diag([4., 9.])
        r = np.ones(2)
        F = np.array([[0., 1.], [0., 1.]])
        t = np.array([0., 1.])
        lam = np.array([4.])
        g = np.array([[0.], [1.]])
        x = np.array([[0.], [1/9]])

        def check(B, ramp):
            return estimate(M, K, lambda f: f, lambda f: np.linalg.solve(K, f),
                            r, F, t, lam, B, g, ramp, np.zeros_like(x), 0., 0., np.array([.5]))

        exact = check(np.array([[1.], [0.]]), x)
        self.assertEqual(exact["force_m"]+exact["modal_m"]+exact["leakage_m"], 0.)
        changed = check(np.array([[1.], [.01]]), x)
        for key in ("force_m", "modal_m", "leakage_m"):
            self.assertGreater(changed[key], 0.)
        self.assertGreater(check(np.array([[1.], [0.]]), x*1.1)["force_m"], 0.)
