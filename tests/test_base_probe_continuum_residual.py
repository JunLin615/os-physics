import unittest

import numpy as np

from benchmarks.base_probe_continuum_residual import balance, derivative, exposures, study, work
from benchmarks.base_probe_ritz import assemble


class ContinuumResidual(unittest.TestCase):
    def test_equilibrium_and_all_free_faces(self):
        body = np.random.default_rng(11).normal(size=(3, 5, 3, 3, 2))
        stress = balance(body)
        np.testing.assert_array_equal(stress, stress.swapaxes(0, 1))
        for i in range(3):
            residual = np.pad(body[i], ((0, 2), (0, 2), (0, 2), (0, 0)))
            for j in range(3):
                d = derivative(stress[i, j], j)
                residual[tuple(slice(n) for n in d.shape)] += d
                for side in ((1,) if j == 0 else (-1, 1)):
                    signs = side**np.arange(stress[i, j].shape[j])
                    traction = np.tensordot(signs, stress[i, j], axes=(0, j))
                    np.testing.assert_allclose(traction, 0., atol=1e-13)
            np.testing.assert_allclose(residual, 0., atol=1e-12)

    def test_virtual_work_identity(self):
        _, stiffness, load = assemble(2)
        u = np.random.default_rng(3).normal(size=(len(load), 1))*1e-5
        body = np.zeros((3, 5, 3, 3, 1))
        body[:, 0, 0, 0] = 1200.
        energy = work(2, body, 0*u)+u.T @ stiffness @ u-2*u.T @ load.sum(axis=1)
        np.testing.assert_allclose(work(2, body, u), energy[0], rtol=1e-13)

    def test_lagged_unit_step(self):
        mean = exposures(.001, .005, [[0., .003]], [1.]*3, [0.]*3, [0.]*3)
        self.assertAlmostEqual(mean[0], 1+np.expm1(-.6)/.6)

    def test_unresolved(self):
        row = study(2, 1, 1, 2)
        estimates = row["estimated_envelope_m"]
        self.assertGreater(estimates[0], 1e-8)
        self.assertTrue(np.all(np.diff(estimates) >= 0))
        with self.assertRaises(ValueError):
            study(1)
