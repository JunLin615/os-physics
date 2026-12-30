import unittest

import numpy as np

from os_physics.contact_history import unload


class ReleaseOnset(unittest.TestCase):
    def test_exit_inside_the_last_ulp(self):
        # At remaining time g the free trial is (g-a,d) on a disk of
        # radius g. Its intersection gives 2ag=a²+d². The initial
        # angular half-ratio a/d gives elementary moments for r=1.
        a = 2.**-53
        for d in (1.e-8, 1.1e-8, 1.25e-8, 1.4e-8, 1.49e-8):
            g = (a*a+d*d)/(2*a)
            ratio = a/d
            state = dict(shear_Pa=[[1.-a, d]], slip_m=[0.], dissipated_J_m2=[0.])
            row = unload(state, 1., [1.], [[1., 0.]])
            exact = [2*g*ratio*np.arctan(1/ratio), (g*ratio)**2*np.log1p(1/ratio**2)]
            np.testing.assert_allclose([row["slip_m"][0], row["dissipated_J_m2"][0]],
                                       exact, rtol=1e-12, atol=0.)
