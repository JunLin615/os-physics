import math
import unittest

import numpy as np

from benchmarks.release_advection import response
from benchmarks.release_modes import response as stationary


class Advection(unittest.TestCase):
    def setUp(self):
        self.a = (9., 1e6, .0001, 3e-5, "fixed")
        self.b = (1., 1e6, .0001, 1e-5, "insulated")
        self.args = (self.a, self.b, .001, math.tau/.001)

    def test_common_frame(self):
        for speed in (0., .5, 1.):
            ref = stationary(*self.args, 1.-speed, 12)*np.exp(1j*math.tau*speed)
            actual = response(*self.args, 1., 12, speed, speed)
            np.testing.assert_allclose(actual, ref, atol=1e-13, rtol=0.)

    def test_relative_motion(self):
        original = response(*self.args, .5, 16, .125, -.25)
        shifted = response(*self.args, .75, 16, .375, 0.)
        np.testing.assert_allclose(shifted, 1j*original, atol=1e-13, rtol=0.)
        reversed_pair = response(self.b, self.a, .001, math.tau/.001, -.5, 16, .25, -.125)
        np.testing.assert_allclose(reversed_pair[::-1], original.conj(), atol=1e-13, rtol=0.)

    def test_uniform_power(self):
        args = (self.a, self.b, .001, 0., 1., 8)
        np.testing.assert_allclose(response(*args, 5., -4.), stationary(*args),
                                   atol=1e-13, rtol=0.)
