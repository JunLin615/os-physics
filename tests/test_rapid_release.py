import unittest

import numpy as np
from scipy.special import digamma

from os_physics.contact_history import unload


class RapidRelease(unittest.TestCase):
    def test_transverse_motion(self):
        # Onset at the initial cap, transverse trial. With y=exp(-2rx)
        # the unsaturated correction is integral_0^1 y^(q/(2r))/(1+y) dy.
        # Pair even and odd terms of its alternating geometric expansion.
        for r in (.5, 1.999999, 2., 2.000001, 100., 1e3, 1e4, 1e6):
            state = dict(shear_Pa=[[1., 0.]], slip_m=[0.], dissipated_J_m2=[0.])
            row = unload(state, 1., [1.], [[0., -r]])
            for q, key in enumerate(("slip_m", "dissipated_J_m2"), start=1):
                a = 1.+q/(2*r)
                expected = .5*(digamma((a+1)/2)-digamma(a/2))
                correction = (1.+r)/q-row[key][0]
                self.assertAlmostEqual(correction, expected,
                                       delta=2e-12+3*np.spacing(1.+r))
