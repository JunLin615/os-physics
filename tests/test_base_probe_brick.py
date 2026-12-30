from fractions import Fraction as Q
import unittest

import numpy as np
from scipy import sparse

from benchmarks.base_probe_brick import audit, bricks, compare, local


class BrickAudit(unittest.TestCase):
    def test_free_element(self):
        M, K = local()
        translations = np.repeat(np.eye(3, dtype=int), 27, axis=0)
        np.testing.assert_array_equal(K @ translations, 0)
        np.testing.assert_array_equal(translations.T @ M @ translations, 30**3*np.eye(3))
        x, y, _ = np.indices((3, 3, 3)).reshape(3, -1)
        np.testing.assert_array_equal(K @ np.r_[-y, x, 0*x], 0)

    def test_patch_and_drive(self):
        for n in (1, 3):
            (_, _), (_, _), (F, scale), (r, _) = bricks(n)
            self.assertEqual(scale*int(F[:, 0].sum()), Q(12, 5)*(1-Q(1, 12*n)))
            w = r.reshape(3, 4*n, 2*n+1, 2*n+1)[2, -1]
            self.assertEqual(w.sum(), 1)
            axis = np.arange(2*n+1)*Q(1, 20*n)
            self.assertEqual(axis @ w @ axis, Q(8*6, 100**2))

    def test_sparse_union(self):
        a = sparse.csr_matrix([[.1, 0.], [0., 0.]])
        b = sparse.csr_matrix([[1, 2], [0, 0]])
        self.assertEqual(compare(a, b, Q(1, 10))["exact_fraction"], "1/5")

    def test_stored_binary64(self):
        row = audit(2)
        for key, limit in zip(("mass_kg", "stiffness_N_m", "load_kg", "readout"),
                              (1e-16, 1e-10, 1e-16, 1e-15)):
            self.assertLess(row[key]["max_abs"], limit)
