from itertools import product
import unittest

import mpmath
import numpy as np

from benchmarks.fin_clock_enclosure import exclude
from benchmarks.fin_clock_ratio import normalize


class ClockRatio(unittest.TestCase):
    def test_same_change_is_absorbed(self):
        row = np.array([.01+.02j, .01-.03j]*4)
        normalized, tail = normalize([row, row], [0., 0.])
        self.assertFalse(normalized.any())
        self.assertFalse(tail.any())

    def test_independent_complex_remainders(self):
        mp = mpmath.mp.clone()
        mp.dps = 75
        vertices = np.array([[.125+.0625j, -.25j]*4, [.25j, -.01]*4])
        radii = [.015625, .0078125]
        columns, errors = normalize(vertices, radii)
        self.assertEqual(errors[0], 0.)
        self.assertFalse(columns[0].any())
        for x, u, v in product((0., .25, .5, 1.), (1., -1., 1j, -1j), (1., -1., 1j, -1j)):
            def mean(row):
                return x*mp.mpc(complex(row[0]))+(1-x)*mp.mpc(complex(row[1]))

            a = mean(vertices[0])+u*radii[0]
            b = mean(vertices[1])+v*radii[1]
            normalized = (1+b)/(1+a)-1
            self.assertLessEqual(abs(normalized-mean(columns[1])), errors[1])
            # The same free complex drive still acts on both channels.
            drive = mp.mpc(2., -1.)
            self.assertLess(abs(drive*(1+a)*(1+normalized)-drive*(1+b)), mp.mpf("1e-68"))

    def test_sub_ulp_subtraction(self):
        a = np.full(8, 2.**-70)
        b = np.full(8, .5)
        columns, errors = normalize([a, b], [0., 0.])
        self.assertEqual(columns[1, 0], .5)
        self.assertGreaterEqual(errors[1], 1.5*2**-70)

    def test_reference_must_not_vanish(self):
        with self.assertRaises(ValueError):
            normalize(np.zeros((2, 8)), [1., 0.])
        with self.assertRaises(ValueError):
            normalize(np.zeros((2, 7)), [0., 0.])
        with self.assertRaises(ValueError):
            exclude(normalize_drive=1)
