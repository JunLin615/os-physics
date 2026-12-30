"""The entire global Q2 space is embedded on every piecewise Q2 mesh."""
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
        target = global_matrices(self.case, 6, 4)
        for cells in ((1, 1, 1), (2, 1, 3)):
            # Evaluate the original global displacement modes at retained nodes.
            x, y, z = [np.polynomial.legendre.legvander(np.linspace(-1, 1, 2*n+1), 2)
                       for n in cells]
            blocks = []
            for i in range(3):
                u = x[:cells[0]+int(i != 0), int(i == 0)::2]
                v = y[:cells[1]+int(i != 1), int(i == 1)::2]
                blocks.append(np.kron(u, np.kron(v, z)))
            R = block_diag(*blocks)
            M, old, new, B, C, G, sensor = matrices(self.case, 6, 4, cells=cells)
            for matrix in M, old, new:
                self.assertGreater(np.linalg.eigvalsh(matrix)[0], 0.)
            restricted = (R.T @ M @ R, R.T @ old @ R, R.T @ new @ R,
                          R.T @ B, C, G, sensor @ R)
            for actual, expected in zip(restricted, target, strict=True):
                self.assertLess(abs(actual-expected).max(), 2e-13*abs(expected).max())

    def test_resolution(self):
        for cells in ((1, 2, 0), (1, False, 2), (1, 1.5, 2)):
            with self.assertRaises(ValueError):
                matrices(self.case, 1, 0, cells=cells)
        for q, lateral in ((0, 0), (2, 1), (2, -2)):
            with self.assertRaises(ValueError):
                matrices(self.case, q, lateral, cells=(1, 1, 1))
