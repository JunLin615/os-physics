import unittest

import numpy as np

from os_physics.contact_history import replace_after_release, release_heat


class Heat(unittest.TestCase):
    def setUp(self):
        xy = .01*np.array([[0, 0], [1, 0], [1, 1], [0, 1]])
        self.a = [[0, 1, 2], [0, 2, 3]]
        self.b = [[6, 5, 4], [6, 4, 3]]
        state = dict(shear_Pa=[[5e5, 0.]]*2, slip_m=[1.]*2, dissipated_J_m2=[1e18]*2)
        self.row = replace_after_release(
            xy[self.a], xy[[[1, 2, 3], [1, 3, 0]]], [np.eye(2)]*2, [np.eye(2)]*2,
            ["old"]*2, ["old", "fresh"], state, 1e12, [5e5]*2, np.zeros((2, 2)))

    def test_shared_nodes_and_different_materials(self):
        heat = release_heat(self.row, self.a, self.b, [1., 3.], [3., 1.], conversion=.8)
        # Each changed half-face centroid has weights (1/2, 1/3, 1/6)
        # for the first face and (1/2, 1/6, 1/3) for the second.
        self.assertEqual(heat["b"]["nodes"], [3, 4, 5, 6])
        np.testing.assert_allclose(heat["a"]["nodal_J"], 2.5e-6*np.array([6, 1, 2, 3])/12)
        np.testing.assert_allclose(heat["b"]["nodal_J"], 2.5e-6*np.array([1, 2, 3, 6])/12)
        self.assertAlmostEqual(heat["unconverted_J"], 1.25e-6, delta=1e-18)
        self.assertLess(abs(heat["projection_residual_J"]), 1e-18)

    def test_weak_partner(self):
        heat = release_heat(self.row, self.a, self.b, [1e18]*2, [1.]*2, conversion=1.)
        self.assertAlmostEqual(heat["b"]["total_J"], 6.25e-24, delta=1e-36)

    def test_invalid(self):
        for ids, e, factor in [(self.a, [0., 1.], 1.), (self.a, [1., 1.], 1.1),
                               ([[1, 1, 2]]*2, [1., 1.], 1.)]:
            with self.assertRaises(ValueError):
                release_heat(self.row, ids, self.b, e, [1., 1.], conversion=factor)
        with self.assertRaisesRegex(ValueError, "complete"):
            release_heat({}, self.a, self.b, [1.]*2, [1.]*2, conversion=1.)
