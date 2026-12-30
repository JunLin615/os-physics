import unittest

import numpy as np

from benchmarks.shoe_strip_graded import _support
from os_physics.contact_heat import relocation_profile


class HeatSupport(unittest.TestCase):
    def test_front(self):
        faces = np.array([[0, 1, 2], [1, 2, 3]])
        pressure = np.array([[-1., -2., -3., 0.], [1., -1., 0., 0.]])
        np.testing.assert_array_equal(_support(pressure, faces), [True, True, True, False])

    def test_move_and_time(self):
        loads = [[1., 0., 0.]]
        z = [[[1., 4., 8.], [3., 2., -1.]]]
        mask = [[[True, True, False], [False, True, False]]]
        for x in (None, [[0., 0.], [1., 0.], [2., 0.]]):
            for maximum, end in ((True, 4.), (False, 1.)):
                p = relocation_profile(loads, z, maximize=maximum, support=mask, positions_m=x)
                self.assertEqual(p["exposure_K"][0], 1.)
                self.assertEqual(p["exposure_K"][-1], end)
        with self.assertRaisesRegex(ValueError, "no supported"):
            relocation_profile([[0., 0., 1.]], z, maximize=True, support=mask)
