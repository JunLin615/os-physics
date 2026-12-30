"""Compare finite heat operators to embedded global polynomial fields."""
import json
from pathlib import Path
import unittest

import numpy as np
from numpy.polynomial.legendre import legvander

from benchmarks.bow_heat_cells import thermal
from benchmarks.bow_piecewise import matrices


class HeatCells(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
        self.case.update(thickness_m=.00071)

    def test_embedding(self):
        for n, p, m, q in [(2, 2, 1, 4), (2, 3, 3, 2), (3, 3, 2, 3), (1, 3, 3, 1)]:
            B, C, G = thermal(self.case, n, p, m, q)
            exact = matrices(self.case, q, q-q%2, cells=(n,)*3, orders=(p,)*3)[3:6]
            # Coefficients of zero-mean symmetric hats are nodal values
            # relative to the omitted central node or pair.
            x = np.linspace(-1, 1, m*q+1)
            P = legvander(x, q)
            mid = m*q//2
            xy = np.vstack((np.eye(1, q//2+1), (P[:mid]-P[mid])[:, ::2]))
            z = np.zeros((len(x), q+1))
            z[:2, :2] = np.eye(2)
            z[2:, 2:] = P[1:-1, 2:]-P[1:-1, :-2]
            R = np.kron(xy, np.kron(xy, z))
            for a, b in zip((B @ R, R.T @ C @ R, R.T @ G @ R), exact, strict=True):
                self.assertLess(abs(a-b).max(), 2e-13*abs(b).max())

    def test_uniform_heat(self):
        B, C, G = thermal(self.case, 2, 3, 3, 2)
        fixed = np.zeros(len(C))
        fixed[:2] = 1.
        area = self.case["width_m"]**2
        self.assertAlmostEqual(fixed @ C @ fixed, 2.4e6*area*.00071, places=15)
        self.assertAlmostEqual(fixed @ G @ fixed, 2e4*area, places=14)
        for form in C, G:
            self.assertGreater(np.linalg.eigvalsh(form)[0], 0.)

    def test_resolution(self):
        for m, q in [(False, 2), (2, 5), (1, 0), (1., 1)]:
            with self.assertRaises(ValueError):
                thermal(self.case, 2, 2, m, q)
