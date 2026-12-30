from fractions import Fraction as Q
import unittest

import mpmath as mp
import numpy as np

from benchmarks.shoe_signed_timing import signed, decay, _SCALE


class SignedTiming(unittest.TestCase):
    def test_decay(self):
        with mp.workdps(100):
            for x in (0, Q(1, 10), Q(1, 2**120), 1, 223, 224, 512):
                a, b = decay(Q(x))
                value = mp.exp(-mp.mpf(x.numerator)/x.denominator)*_SCALE
                self.assertLessEqual(a, value)
                self.assertGreaterEqual(b, value)

    def test_repeated(self):
        output = np.tile([1., -1.], (5, 1))
        state = np.array([-2., -2.]), np.ones((1, 2)), output
        data = signed(state, np.ones(1), .25, [0, 1])
        self.assertFalse(data.any())

    def test_opposite_signs(self):
        output = np.tile([1., -1.], (5, 1))
        state = np.array([-1., -2.]), np.eye(2), output
        data = signed(state, np.array([1., .75]), .5, [.125, .875])
        lo, hi = data[0, 0]
        with mp.workdps(80):
            def value(t):
                return mp.exp(t-1)-.75*mp.exp(2*t-2)
            for i in range(49):
                t = .125+i/64
                diff = value(t)-value(.5)
                self.assertLessEqual(mp.mpf(lo.numerator)/lo.denominator, diff)
                self.assertGreaterEqual(mp.mpf(hi.numerator)/hi.denominator, diff)
        self.assertFalse(signed(state, np.ones(2), .5, [.5, .5]).any())
