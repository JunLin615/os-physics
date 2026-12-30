"""Embed global polynomials in continuous piecewise displacement spaces."""
import json
from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import block_diag

from benchmarks.bow_piecewise import matrices
from benchmarks.bow_transient import matrices as global_matrices


class Piecewise(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
        self.case.update(degree=2, thickness_m=.0007)

    def test_embedded_polynomials(self):
        for cells, orders in [((1, 1, 1), (2, 2, 2)), ((2, 1, 3), (2, 2, 2)),
                              ((1, 2, 1), (3, 3, 4)), ((2, 1, 2), (4, 3, 2)),
                              ((1, 1, 1), (1, 1, 1))]:
            p = min(orders)
            target = global_matrices(dict(self.case, degree=p), 6, 4)
            # Evaluate the original global displacement modes at retained nodes.
            x, y, z = [np.polynomial.legendre.legvander(np.linspace(-1, 1, n*k+1), p)
                       for n, k in zip(cells, orders, strict=True)]
            blocks = []
            for i in range(3):
                u = x[:(len(x)+int(i != 0))//2, int(i == 0)::2]
                v = y[:(len(y)+int(i != 1))//2, int(i == 1)::2]
                blocks.append(np.kron(u, np.kron(v, z)))
            R = block_diag(*blocks)
            M, old, new, B, C, G, sensor = matrices(self.case, 6, 4, cells=cells, orders=orders)
            for matrix in M, old, new:
                self.assertGreater(np.linalg.eigvalsh(matrix)[0], 0.)
            restricted = (R.T @ M @ R, R.T @ old @ R, R.T @ new @ R,
                          R.T @ B, C, G, sensor @ R)
            if p == 1:
                # Whole-face quadratic moment vanishes on global linear fields.
                # Check each against zero on its physical inverse-length scale.
                for value in (target[-1], restricted[-1]):
                    self.assertLess(abs(value).max()*self.case["width_m"], 1e-14)
                target, restricted = target[:-1], restricted[:-1]
            for actual, expected in zip(restricted, target, strict=True):
                self.assertLess(abs(actual-expected).max(), 2e-13*abs(expected).max())

    def test_resolution(self):
        for cells in ((1, 2, 0), (1, False, 2), (1, 1.5, 2)):
            with self.assertRaises(ValueError):
                matrices(self.case, 1, 0, cells=cells)
        for order in (False, 0, 1.5, 5):
            with self.assertRaises(ValueError):
                matrices(self.case, 1, 0, cells=(1, 1, 1), orders=(2, order, 2))
        for q, lateral in ((0, 0), (2, 1), (2, -2)):
            with self.assertRaises(ValueError):
                matrices(self.case, q, lateral, cells=(1, 1, 1))
