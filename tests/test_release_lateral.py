import math
import unittest

from benchmarks.release_slab import surface


class Lateral(unittest.TestCase):
    def test_identical_thick_layers(self):
        # At the surface integrate the half-space impulse with lateral
        # damping exp(-alpha*q²*t), equal split and a declining power ramp.
        layer = (1., 1e6, .01, 0., "fixed")
        t = .001
        scale = 1/(1000*math.sqrt(math.pi*t))
        mean = surface(layer, layer, t, 0.)
        self.assertAlmostEqual(mean, scale*2/3, delta=1e-14)
        for x in (.5, 2., 5.):
            q = x/math.sqrt(1e-6*t)
            reference = scale*(math.sqrt(math.pi)*math.erf(x)/2-x*math.exp(-x*x))/x**3
            self.assertAlmostEqual(surface(layer, layer, t, q), reference, delta=1e-14)

    def test_perfect_interface(self):
        a = (9., 1e6, .0001, 0., "fixed")
        b = (1., 1e6, .0001, 0., "insulated")
        self.assertAlmostEqual(surface(a, b, .001, 1e4), surface(b, a, .001, 1e4), delta=1e-14)
        with self.assertRaises(ValueError):
            surface(a, b, .001, -1.)
