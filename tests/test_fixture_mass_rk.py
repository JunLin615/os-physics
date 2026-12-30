import unittest

import numpy as np

from benchmarks.fixture_mass_rk import check, coefficients, integrate
from benchmarks.fixture_transfer import GAP, tetra_model
from benchmarks.fixture_trilinear import assemble


class AdaptiveMass(unittest.TestCase):
    def test_moving_stiffness_and_cubic_load(self):
        body = tetra_model(dict(plane=1, layers=1, gap_nm=GAP), 2, False)["structure"]
        counts = (10, 2, 1)
        field = np.linspace(.2, .4, len(body["nodes_m"]))
        rise = np.linspace(-.1, .1, len(field))
        k0, f0, *_ = assemble(body, field, counts)
        u = np.linspace(-2.e-8, 1.e-8, len(f0))
        free = np.arange(1, len(u), 2)
        dk, a, b, c = coefficients(body, field, rise, counts, dict(free=free, initial=u))
        x = .173
        k, f, *_ = assemble(body, field+x*rise, counts)
        np.testing.assert_allclose((f-f0-(k-k0) @ u)[free], x*(a+x*(b+x*c)), atol=1.e-13)
        np.testing.assert_allclose((k-k0)[free][:, free].toarray(),
                                   x*dk.toarray(), atol=1.e-6)

    def test_clipped_exposure(self):
        # Unit angular frequency from rest under constant forcing.
        gate = (.13, 1.21)
        target = 2.*(1.-(np.sin(gate[1])-np.sin(gate[0]))/(gate[1]-gate[0]))
        out = integrate(lambda x, u, v: 1.-u, np.array([2.]), 3., gate, 1.e-10)
        self.assertAlmostEqual(out["mean_nrad"], target, places=9)

    def test_invalid(self):
        for kw in (dict(betas=[]), dict(betas=[np.nan]), dict(tolerances=[0.]),
                   dict(tolerances=[])):
            with self.assertRaises(ValueError):
                check(**kw)
