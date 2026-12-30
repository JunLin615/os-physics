import unittest

import numpy as np

from os_physics.contact_edge import storage


class EdgeStorage(unittest.TestCase):
    def test_stretched_ramp_translation(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
        f = [[0, 1, 3], [0, 3, 2]]
        # Current width doubles. Left edge sweeps 0.4, hence reference
        # area 0.2. Penetration z-.5 has positive square integral 1/24.
        a = np.column_stack([yz[:, 1]-.5, 2*yz[:, 0], yz[:, 1]])
        b = a.copy()
        b[:, 0] = 0.
        for k, side in enumerate(("exit", "entry")):
            run = storage(yz, f, [a, a], f, [b, b+[0., .4, 0.]][::1-2*k], 24., 12., .5)
            self.assertAlmostEqual(run[side]["area_m2"], .2)
            self.assertAlmostEqual(run[side]["loaded_m2"], .1)
            self.assertAlmostEqual(run[side]["normal_J"], .1)
            self.assertAlmostEqual(run[side]["shear_cap_J"], .05)

    def test_translation_of_both(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
        f = [[0, 1, 2]]
        a = np.column_stack([np.ones(3), yz])
        path = np.array([a, a+[0., .2, .2]])
        r = storage(yz, f, path, f, path-[1., 0., 0.], 1., 1., .2)
        for side in r.values():
            self.assertAlmostEqual(side["area_m2"], 0., delta=1e-14)
