import math
import unittest

from benchmarks.release_images import response as images
from benchmarks.release_modes import response as modes
from benchmarks.release_poles import response
from benchmarks.release_slab import moving_surface


class Poles(unittest.TestCase):
    def test_equal_layers(self):
        q = math.tau/.001
        for rear, depth, speed in (("fixed", .01, 25.), ("fixed", 1e-5, -25.),
                                   ("insulated", 1e-5, 50.)):
            layer = (1., 1e6, depth, 0., rear)
            row = images((1., 1e6, depth, rear), .001, q, speed, 24)
            value = response(layer, layer, .001, q, speed)
            self.assertLess(abs(value-complex(row["cosine"], row["sine"])), 1e-14)

    def test_unequal_layers(self):
        a = (9., 1e6, .0001, 3e-5, "fixed")
        b = (1., 1e6, .0001, 1e-5, "fixed")
        q = math.tau/.001
        for speed in (0., 1.):
            direct = complex(*moving_surface(b, a, .001, q, speed))
            self.assertLess(abs(response(b, a, .001, q, speed)-direct), 1e-15)
        ref = response(b, a, .001, q, 25.)
        error = [abs(modes(a, b, .001, q, 25., n)[1]-ref) for n in (32, 128)]
        self.assertLess(error[1], 5e-8)
        self.assertLess(error[1], .07*error[0])
