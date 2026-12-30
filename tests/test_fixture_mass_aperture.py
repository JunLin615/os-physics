from itertools import combinations
from types import SimpleNamespace
import unittest

import numpy as np

from benchmarks.fixture_mass_aperture import aperture, readout
from benchmarks.fixture_transfer import GAP, tetra_model


class AreaContrast(unittest.TestCase):
    def test_quadratic_exactness(self):
        for reversed_z in (False, True):
            body = tetra_model(dict(plane=1, layers=2, gap_nm=GAP), 2, reversed_z)["structure"]
            xyz = np.asarray(body["nodes_m"])
            edges = sorted({tuple(sorted(e)) for cell in body["tetrahedra"]
                            for e in combinations(cell, 2)})
            mids = xyz[np.asarray(edges)].mean(axis=1)
            x, y, z = np.vstack((xyz, mids)).T
            w = aperture(body).reshape(-1, 3)
            self.assertTrue((w[:, :2] == 0.).all())
            self.assertTrue((w[z != .004, 2] == 0.).all())
            # Equal-width windows, common quadratic central moments cancel.
            self.assertAlmostEqual(w[:, 2] @ ((x*x+x*y+y*y)*1.e-9), -.020, places=14)
            self.assertAlmostEqual(w[:, 2] @ (x*1.e-9), -1., places=14)
            with self.assertRaises(ValueError):
                aperture(dict(body, tetrahedra=body["tetrahedra"][:1]))

    def test_clipped_dense(self):
        sol = SimpleNamespace(t=np.array([0., .2, .46, .7, 1.]),
                              sol=lambda t: np.array([t**7, t**2, t, t]))
        gate = (.12, .54)
        exact = [(gate[1]**k-gate[0]**k)/(k*(gate[1]-gate[0])) for k in (8, 3)]
        np.testing.assert_allclose(readout(sol, np.eye(2), gate), exact, atol=1.e-15)
        with self.assertRaises(ValueError):
            readout(sol, np.eye(2), (.1, 1.1))
