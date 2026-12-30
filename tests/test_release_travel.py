import math
import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.release_slab import moving_surface


class Travel(unittest.TestCase):
    def test_impulse(self):
        slab = (1., 1e6, .01, 0., "fixed")
        t = .001
        q = math.tau/.001
        for speed in (-1., 0., .25):
            actual = moving_surface(slab, slab, t, q, speed)
            for value, trig in zip(actual, (math.cos, math.sin)):
                def kernel(u):
                    return 2*u*u*math.exp(-1e-6*q*q*t*u*u)*trig(q*speed*t*(1-u*u))

                ref = quad(kernel, 0., 1., epsabs=1e-12, epsrel=1e-12)[0]
                self.assertAlmostEqual(value, ref/(1000*math.sqrt(math.pi*t)), delta=1e-14)

    def test_invalid(self):
        with self.assertRaisesRegex(ValueError, "multi-cycle"):
            moving_surface(None, None, .001, math.tau/.001, 25.)
        with self.assertRaises(ValueError):
            moving_surface(None, None, .001, np.inf, .1)
