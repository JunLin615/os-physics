import unittest

import numpy as np
from mpmath import mp

from os_physics.contact_history import unload


class NearReversal(unittest.TestCase):
    def test_late_rotation(self):
        state = dict(shear_Pa=[[1., 0.]], slip_m=[0.], dissipated_J_m2=[0.])
        for delta in (0., 1e-4, 1e-8, 1e-12):
            row = unload(state, 1., [1.], [[1., -delta]])
            actual = [row["slip_m"][0], row["dissipated_J_m2"][0]]
            if not delta:
                self.assertEqual(actual, [0., 0.])
                continue
            # Independent direct integration in remaining closed fraction z.
            with mp.workdps(55):
                r = mp.sqrt(1+mp.mpf(delta)**2)
                start = mp.atanh(-1/r)

                def rate(z):
                    return 1+r*mp.tanh(start-r*mp.log(z))

                cuts = [0., delta, mp.sqrt(delta), 1.]
                expected = [float(mp.quad(rate, cuts)), float(mp.quad(lambda z: z*rate(z), cuts))]
            np.testing.assert_allclose(actual, expected, rtol=1e-11, atol=0.)
