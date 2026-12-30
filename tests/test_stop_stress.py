import unittest

import numpy as np
from numpy.polynomial import legendre

from benchmarks.stop_hidden import setup
from benchmarks.stop_stress import _cells, _shears, elastic, study, tensor, E, L, W


class AdmissibleStress(unittest.TestCase):
    def test_divergence_and_free_boundaries(self):
        # Differentiate every stress column independently on a grid
        # including the boundaries. Each correction has degree <= 5.
        x = np.linspace(-1., 1., 7)
        n = len(x)
        v = legendre.legvander(x, n-1)
        derivative = v[:, :-1] @ legendre.legder(np.linalg.inv(v))
        modes = np.concatenate(list(_shears(x, 4)), axis=2).reshape(6, n, n, n, -1)
        for i, row in enumerate(((0, 3, 4), (3, 1, 5), (4, 5, 2))):
            divergence = 0.
            for j, component in enumerate(row):
                values = np.moveaxis(modes[component], j, 0)
                for end in (0, -1):
                    if (j, end) != ((0, 0), (0, -1), (2, 0))[i]:
                        np.testing.assert_allclose(values[end], 0., atol=1.e-10)
                diff = np.tensordot(2*derivative/(L, W, W)[j], values, axes=1)
                divergence += np.moveaxis(diff, 0, j)
            scales = modes.reshape(-1, modes.shape[-1])
            scales = abs(scales).max(axis=0)/W
            np.testing.assert_allclose(divergence/scales, 0., atol=1.e-11)

    def test_virtual_work(self):
        # Overintegrate against higher degree constrained virtual fields.
        x, w = legendre.leggauss(8)
        weights = np.outer([1, 1, 1, 2, 2, 2], tensor(w, w, w))
        modes = np.concatenate(list(_shears(x, 3)), axis=2)
        rng = np.random.default_rng(7395)
        for _ in range(4):
            u = rng.normal(size=(3, 6, 6, 6))
            u[0, 0] = 0.
            u[1, 1] = 0.
            u[2, :, :, 0] = 0.
            strain = elastic(x, 5, u.reshape(3, -1))/E
            work = np.einsum("ij,ijk->k", weights*strain, modes)
            scale = np.einsum("ij,ijk->k", weights*abs(strain), abs(modes))
            self.assertLess(max(abs(work)/scale), 1.e-12)

    def test_projection(self):
        # Nonaligned piecewise constant field. Compare each Legendre
        # coefficient against direct cell integration at fresh Gauss nodes.
        x, w = legendre.leggauss(6)
        field = np.arange(11.)**2
        m = _cells(x, len(field))
        projected = (m.T @ field)*2/(w*len(field))
        t, q = legendre.leggauss(7)
        y = -1+(2*np.arange(11)[:, None]+1+t)/11
        for j in range(6):
            self.assertAlmostEqual((w*x**j) @ projected, field @ y**j @ q/11, places=11)

    def test_uniform(self):
        _, reference = setup(1)
        out = study(3, 16, 2, 0., 0.)
        np.testing.assert_allclose(out["impulse_N_s"], reference["impulse_N_s"], atol=1.e-7)
        np.testing.assert_allclose(out["offset_m"], 0., atol=1.e-8)

    def test_direction(self):
        coarse = study(3, 32, 32)
        fine = study(4, 32, 32)
        self.assertLess(coarse["offset_m"][1][0], 0.)
        lo, hi = fine["offset_m"][1]
        self.assertGreater(lo, 0.)
        self.assertLess(lo, 300.e-6)
        self.assertGreater(hi, 300.e-6)
        with self.assertRaisesRegex(ValueError, "tail"):
            study(3, 8, 2, load_N=10.)
