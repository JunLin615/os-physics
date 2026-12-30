from itertools import product
import unittest

import mpmath
import numpy as np

from benchmarks.fin_clock_enclosure import Enclosure, _decay, exclude
from benchmarks.fin_joint_clock import channel
from benchmarks.fin_ramps import integrate


def fixture():
    gates = [[0., 1.], [3., 4.], [6., 7.]]
    return dict(frequency_Hz=.125, span=gates, bead=gates)


class ClockEnclosure(unittest.TestCase):
    def test_plateau_all_corners(self):
        mp = mpmath.mp.clone()
        mp.dps = 65
        run = dict(fixture(), bead=[[-6., -5.]])
        port = 1.-.5j
        filt = Enclosure(run, 0, 0, port)
        centre, half = [.12, 20., 0.], [.02, 20., .5]
        z, jac, variation, remainder = filt.evaluate(centre, half)
        s = 2j*mp.pi*run["frequency_Hz"]
        factor = 500*port/(1+s*.3)
        self.assertLess(variation[0], 10.)
        self.assertLess(remainder[0], 1.)
        for signs in product((-1, 1), repeat=3):
            delta = [mp.mpf(h)*x for h, x in zip(half, signs)]
            d, r, _ = (c+t for c, t in zip(centre, delta))
            a, b = (t*(1+r/10**6)-d for t in (-6, -5))
            actual = factor*(mp.exp(s*b)-mp.exp(s*a))/(s*(b-a))
            linear = sum(mp.mpc(complex(v))*t for v, t in zip(jac[0], delta))
            self.assertLessEqual(abs(actual-z[0]), variation[0])
            self.assertLessEqual(abs(actual-z[0]-linear), remainder[0])

    def test_ramp_readings(self):
        run = fixture()
        port = 1.+.25j
        centre = np.array([.12, 20., 0.])
        half = np.array([.02, 20., .5])
        filt = Enclosure(run, 0, 1, port)
        z, jac, v, error = filt.evaluate(centre, half)
        for sign in (-1, 1):
            direct = 1e6*integrate(run["frequency_Hz"], *channel(run, 0, 1, *(centre+sign*half)),
                                   .0005*port)
            self.assertTrue(np.all(abs(direct-z.real) <= v))
            self.assertTrue(np.all(abs(direct-z.real-sign*jac.real@half) <= error))
        shifted = z.real/1e6+.00001
        self.assertAlmostEqual(float(filt.target_error(centre[:2], shifted, 0.)), 10.)
        with self.assertRaises(ValueError):
            filt.evaluate(centre, 2*half)
        with self.assertRaises(ValueError):
            filt.evaluate(centre, half, nominal=False)

    def test_decay(self):
        from fractions import Fraction as Q
        for t in (Q(), Q(1, 5), Q(15), Q(100)):
            self.assertTrue(np.exp(-float(t)) <= float(_decay(t)) <= 1.)
        with self.assertRaises(ValueError):
            exclude(budget=-1)
