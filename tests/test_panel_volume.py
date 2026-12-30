import unittest

import numpy as np
from scipy.linalg import eigh

from benchmarks.panel_tensor import axis
from benchmarks.panel_volume import model, step, transverse


class Volume(unittest.TestCase):
    def test_contour(self):
        for time in (.02, .2):
            self.assertAlmostEqual(step(lambda s: 1/(s+10), time), np.exp(-10*time), places=11)

    def test_full_matrix(self):
        _, mx, kx, _ = axis([0, 1], 2)
        y, my, _, _, py = transverse(1, .55, .95)
        _, mz, _, _, pz = transverse(1, 0., .5)
        ky = axis([0, .55, .95, 1], 2)[2]
        kz = axis([0, .5, 1], 2)[2]
        def product(a, b, c):
            return np.kron(a, np.kron(b, c))
        C = product(mx, my, mz)
        K = .1*(product(kx, my, mz)+product(mx, ky, mz)+product(mx, my, kz))
        K += .1*product(np.diag([1, 0, 1]), my, mz)
        face = product(np.diag([0, 0, 1]), py, pz)
        q = np.tile(2*np.repeat(y-.5, len(mz)), 3)
        load = product(np.diag([0, 0, 1]), my, mz) @ q
        C, K = np.pad(C, (0, 2)), np.pad(K+.8*face, (0, 2))
        C[-2:, -2:] = np.diag([.00205, .002])
        K[-2, :-2] = K[:-2, -2] = -.9*face.sum(axis=1)
        K[-2:, -2:] = [[.2, -.02], [-.02, .04]]
        load = np.r_[load-.15*face @ q, .01, 0.]
        rates, modes = eigh(K, C)
        f = model(1, 1, 1, h=9000.)
        for t in (.02, .1, .2):
            expected = modes[-2] @ ((modes.T @ load)*(-np.expm1(-rates*t)/rates))
            self.assertAlmostEqual(step(f, t), expected, places=9)

    def test_detached(self):
        self.assertEqual(step(model(2, 3, 2, h=0., bead=0.), .02), 0.)
        with self.assertRaises(ValueError):
            model(2, 3, 2, h=-1)
