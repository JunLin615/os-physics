import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.ringdown_modes import T, beam, kernel, solid
from benchmarks.pulse_planes import modal, pulse


class RingdownModes(unittest.TestCase):
    def test_impulse_quadrature(self):
        w = 2*np.pi*1300
        damping = 1 + 1e-6*w*w
        wd = np.sqrt(w*w-damping*damping)

        def response(t):
            def integrand(s):
                return ((1-abs(s-1))*np.exp(-damping*(t-s)*T)*np.sin(wd*(t-s)*T))
            return -T*quad(integrand,0.,2.,points=[1])[0]/wd

        self.assertAlmostEqual(kernel(w), 4*quad(response,2.,2.25)[0], delta=1e-18)
        with self.assertRaises(ValueError):
            kernel(1.)

    def test_six_modes(self):
        reference, _ = modal(pulse(4))
        row = solid(1)
        self.assertAlmostEqual(reference["reading_rad"], row["combined_rad"], delta=1e-14)
        self.assertLess(row["first_rad"], 0.)
        self.assertGreater(beam()["first_rad"], 0.)
