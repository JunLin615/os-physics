import unittest

import numpy as np

from benchmarks.feedback_solid_parity import full_kernel
from benchmarks.feedback_solid_sectors import compare, exchange, factors


class PrismSectors(unittest.TestCase):
    def test_full_prism_spectrum(self):
        m, modes = 3, 48
        n = 2*m
        # Reflect across the actual prism diagonal, (x,y) -> (-y,-x).
        U = exchange(n).reshape(n, n, -1)[:, ::-1].reshape(n*n, -1)
        G = U.T @ full_kernel(m, modes) @ U
        slope = np.add.outer(np.arange(m), np.arange(m))-1.5
        index = [2, 1, 0, 0, 1, 2]
        d = slope[np.ix_(index, index)].ravel()
        L = np.linalg.cholesky(G)
        expected = np.linalg.eigvalsh(L.T @ (U.T*d) @ U @ L)
        values = []
        for _, basis, low, _ in factors(m, modes):
            reduced = (basis*basis).T @ slope.ravel()
            values.extend(np.linalg.eigvalsh((low.T*reduced) @ low))
        np.testing.assert_allclose(np.sort(values), expected, atol=1e-12, rtol=1e-12)

    def test_even_sector_crosses(self):
        rows = compare(4, 64)["rows"]
        self.assertGreater(max(t["even_even"]["lower"] for t in rows), 1.)
        self.assertLess(max(t["odd_odd"]["upper"] for t in rows), .7)
        self.assertLess(max(t["odd_even"]["upper"] for t in rows), .9)
