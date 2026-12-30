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

    def test_release(self):
        from scipy.sparse import csr_matrix
        from benchmarks.fixture_mass_rk import release_horizontal

        free = np.array([2, 3, 5, 6, 7, 8])
        initial = np.array([0., 0., 1., 0., 0., 2., 0., 0., 3.])
        trace = csr_matrix(-np.eye(6)[[0, 2, 5]])
        state = dict(free=free, initial=initial, cut_law=(trace, (3,), .1, 8))
        released = release_horizontal(state)
        np.testing.assert_array_equal(released["free"], np.arange(9))
        np.testing.assert_array_equal(released["cut_law"][0] @ initial, trace @ initial[free])
        np.testing.assert_array_equal(state["free"], free)
        with self.assertRaises(ValueError):
            release_horizontal(dict(state, free=np.array([1, 2, 3, 4, 5, 6])))
        with self.assertRaises(ValueError):
            release_horizontal(dict(state, cut_law=(csr_matrix(np.ones((1, 6))),)))

    def test_unpinned_pad_work(self):
        from scipy.sparse import diags
        from benchmarks.fixture_mass_rk import horizontal_pads, model

        counts = (10, 2, 1)
        body = tetra_model(dict(plane=1, layers=1, gap_nm=GAP), 2, False)["structure"]
        from benchmarks.fixture_trilinear import solve

        state = {}
        solve(body, np.zeros(66), counts, linearization=state)
        b = state["B"]
        support = b.T @ diags(state["springs"]*state["bilateral"]) @ b
        matrix = horizontal_pads(support, .7)
        uniform = np.tile([1., 2., 3.], matrix.shape[0]//3)
        force = (matrix @ uniform).reshape(-1, 3)
        expected = .7*1.e12*24.e-6*np.array([1., 2., 0.])
        np.testing.assert_allclose(force.sum(axis=0), expected, rtol=1.e-13, atol=0.)
        with self.assertRaises(ValueError):
            model({}, pad_ratio=.1)
        with self.assertRaises(ValueError):
            horizontal_pads(matrix, 1.)
        with self.assertRaises(ValueError):
            horizontal_pads(support, -.1)

    def test_invalid(self):
        for kw in (dict(betas=[]), dict(betas=[np.nan]), dict(tolerances=[0.]),
                   dict(tolerances=[])):
            with self.assertRaises(ValueError):
                check(**kw)
