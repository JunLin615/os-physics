import unittest

import numpy as np
from mpmath import mp

from os_physics.modal_design import _sample_moments


class ClockContrast(unittest.TestCase):
    def test_below_timestamp_spacing(self):
        t = np.array([.5, .75])
        x, y = 2.**-61, 2.**-65
        self.assertEqual(.5+x, .5)
        ctx = mp.clone()
        ctx.dps = 80
        for cutoff in (None, 3.):
            _, terms = _sample_moments(np.array([1.]), 1., 0., (t, np.eye(2), None),
                                       cutoff, 0., 0., x, y)
            def sample(a, b):
                time = ctx.mpf(.5)+a*ctx.mpf(x)+b*ctx.mpf(y)
                pole = 2*ctx.pi*ctx.j
                value = ctx.exp(time*pole)
                if cutoff is None:
                    return value
                rate = 2*ctx.pi*cutoff
                return (rate*value+pole*ctx.exp(-rate*time))/(rate+pole)
            for term, powers in zip(terms, [(1, 0), (0, 1), (1, 1)]):
                ref = sum(a**powers[0]*b**powers[1]*sample(a, b)/4
                          for a in (-1, 1) for b in (-1, 1))
                self.assertLess(abs(complex(*term[0, 0])/complex(ref)-1), 2.e-14)
