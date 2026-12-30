import unittest

import numpy as np
from scipy.linalg import expm

from benchmarks.panel_tensor import axis, compare
from benchmarks.panel_strip import step


class Tensor(unittest.TestCase):
    def test_moments(self):
        for p in (1, 2):
            x, m, k, w = axis([0., .2, .8, 1.], p, [.55, .95])
            for i in range(p+1):
                self.assertAlmostEqual(w @ x**i, (.95**(i+1)-.55**(i+1))/(.4*(i+1)))
                self.assertAlmostEqual(x**i @ m @ x**i, 1/(2*i+1))
                self.assertAlmostEqual(x**i @ k @ x**i, i*i/(2*i-1))

    def test_full_matrices(self):
        for p in (1, 2):
            _, mx, kx, _ = axis([0., .75, 1.], p)
            y, my, ky, w = axis([0., .5, 1.], p, [.55, .95])
            mx, kx = mx[1:, 1:], kx[1:, 1:]
            mass = 100*np.kron(mx, my)
            stiff = 10*(np.kron(kx, my)+np.kron(mx, ky))
            force = np.zeros(len(mass))
            force[-len(y):] = .01*my @ (2e4*(y-.5))
            steady = np.linalg.solve(stiff, force)
            op = expm(-.1*np.linalg.solve(mass, stiff))
            peak = steady-op @ steady
            row = compare(2, p)
            self.assertAlmostEqual(w @ peak[-len(y):], row["switch_K"])
            self.assertAlmostEqual(w @ (op @ peak)[-len(y):], row["final_K"])

    def test_refined(self):
        row = compare(32, 2)
        self.assertLess(abs(row["switch_K"]-step(.1, [.55, .95], modes=256)[0]), 1e-6)
        a, b = row["hot_s"]
        self.assertTrue(.020921 < a <= b < .020922)
        with self.assertRaises(ValueError):
            compare(2, 3)
