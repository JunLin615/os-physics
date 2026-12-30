import math
import unittest

import numpy as np

from benchmarks.release_images import response as images
from benchmarks.release_modes import response
from benchmarks.release_slab import moving_surface


class Layers(unittest.TestCase):
    def test_reflections(self):
        q = math.tau/.001
        for rear in ("fixed", "insulated"):
            slab = (1., 1e6, 1e-5, 1e-5, rear)
            ref = images((*slab[:3], rear), .001, q, 25., 24)
            expected = complex(ref["cosine"], ref["sine"])
            errors = []
            for n in (32, 64):
                values = response(slab, slab, .001, q, 25., n)
                errors.append(max(abs(values-expected)))
            self.assertLess(errors[1], 2e-9)
            self.assertLess(errors[1], .26*errors[0])

    def test_unequal_layers(self):
        a = (9., 1e6, .0001, 3e-5, "fixed")
        b = (1., 1e6, .0001, 1e-5, "fixed")
        q = math.tau/.001
        expected = complex(*moving_surface(a, b, .001, q, 1.))
        first = response(a, b, .001, q, 1., 128)
        self.assertLess(abs(first[0]-expected), 1e-8)
        other = response(b, a, .001, q, -1., 128)
        np.testing.assert_allclose(first, other[::-1].conj(), atol=1e-13, rtol=0.)

    def test_constant_mode(self):
        a = (1., 1e6, 1e-5, 1e-5, "insulated")
        mean = response(a, a, .001, 0., 0., 16)
        # Accumulated unit energy, half in each layer, surface above mean.
        self.assertGreater(mean[0].real, .05)
        self.assertEqual(mean[0].imag, 0.)
