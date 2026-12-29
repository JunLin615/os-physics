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

    def test_condensed_mechanics(self):
        from benchmarks.shoe_restart import coupon
        model, node = coupon()
        kw = dict(gap_m=5.15e-6, watch=node, sample_s=[0., .25, .75, 1.])
        a, b = [reference(model["structure"], condensed=flag, **kw) for flag in (False, True)]
        np.testing.assert_allclose(a["switch_s"], b["switch_s"], rtol=0., atol=1e-8)
        for x, y in zip(a["samples"], b["samples"]):
            for key, tol in (("temperature_K", 1e-8), ("heat_J", 1e-8),
                             ("compression_N", 1e-6), ("signed_pressure_Pa", .01)):
                np.testing.assert_allclose(x[key], y[key], rtol=0., atol=tol)
