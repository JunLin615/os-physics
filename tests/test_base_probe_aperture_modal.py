"""Signed tail checks on analytically solvable controls."""
import unittest

import numpy as np

from benchmarks.base_probe_aperture_modal import projections, root_shift, summarize


class Modal(unittest.TestCase):
    def test_rotated_modes(self):
        # Two equal frequencies must be included or dropped together.
        square = (2*np.pi*np.array([1., 1., 3.]))**2
        read = np.array([[2., 1., -1.]])
        vectors = np.array([[.6, -.8, 0.], [.8, .6, 0.], [0., 0., -1.]])
        full, delta, kept, tail = projections(square, vectors, read, read+.5, (1,))
        self.assertEqual(kept[1], 2)
        np.testing.assert_allclose(full[2], kept[2]+tail[2])
        np.testing.assert_allclose(delta[2] @ vectors.T, .5)
        np.testing.assert_allclose(tail[2] @ vectors.T, [[0., 0., -1.]])
        with self.assertRaises(ValueError):
            list(projections(square, vectors, read, read, (4,)))

    def test_same_clock(self):
        # Full z - .6 + offset, truncated z - .5 + offset.
        segments = [(0., 1.)]
        full = np.zeros((9, 4))
        full[:5, 0] = np.linspace(-.6, .4, 5)
        full[:5, 1] = .2
        full[5:, 0] = 1.
        tail = np.zeros_like(full)
        tail[:5, 0] = -.1

        def roots(block):
            return summarize(block.T[None], segments, True)["crossings"][0]

        for sign in (1, -1):
            args = roots(sign*full), roots(sign*(full-tail)), segments
            shift = root_shift(sign*full, sign*tail, *args)
            np.testing.assert_allclose(shift, [.1, .1], atol=1e-15, rtol=0)
        full[5:, 3] = 2.
        self.assertIsNone(root_shift(full, tail, *args))
        self.assertIsNone(root_shift(full, tail, [], [], segments))

    def test_nonuniform_tail(self):
        # On [2,6], F = z - 4 and G = (z - 5)/2. The tail on the
        # entire interval includes zero, while its value at z=5 is 1.
        segments = [(2., 6.)]
        full = np.zeros((9, 4))
        full[:5, 0] = np.arange(-2., 3.)
        full[5:, 0] = 1.
        tail = full/2
        tail[:5, 0] += .5
        complete, truncated = [summarize(x.T[None], segments, True)["crossings"][0]
                               for x in (full, full-tail)]
        lo, hi = root_shift(full, tail, complete, truncated, segments)
        self.assertLess(lo, -1.)
        self.assertGreater(hi, -1.)
        self.assertLess(hi-lo, .001)
