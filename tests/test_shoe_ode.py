import unittest

import numpy as np

from benchmarks.shoe_ode import moments, reference
from benchmarks.cut_shoe import case
from os_physics import solve


class IndependentShoe(unittest.TestCase):
    def test_corner_and_complement(self):
        d = np.array([1., -1., -1.])
        A, B = moments(d)
        C, D = moments(-d)
        self.assertAlmostEqual(A.sum(), .25)
        self.assertAlmostEqual(B.sum(), 1/12)
        self.assertAlmostEqual(D.sum(), 5/12)
        np.testing.assert_allclose(A+C, (1+np.eye(3))/12)
        np.testing.assert_allclose(A @ d, B.sum(axis=1))

    def test_integrator(self):
        mesh = solve(case(2, 1))["case"]["structure"]
        a, b = [reference(mesh, tol) for tol in (1e-8, 1e-11)]
        self.assertAlmostEqual(a["heat_J"], b["heat_J"], places=7)
        self.assertAlmostEqual(a["compression_N"], b["compression_N"], places=6)
        self.assertAlmostEqual(b["heat_J"], 2.42952138, places=7)
        self.assertAlmostEqual(b["compression_N"], 964.692005, places=5)
