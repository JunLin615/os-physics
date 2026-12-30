import unittest

import numpy as np

from os_physics.contact_history import remap, unload


class Unloading(unittest.TestCase):
    def setUp(self):
        xy = .01*np.array([[0, 0], [1, 0], [1, 1], [0, 1]])
        self.old = xy[[[0, 1, 2], [0, 2, 3]]]
        self.new = xy[[[1, 2, 3], [1, 3, 0]]]
        self.axes = np.array([np.eye(2), [[0., 1.], [-1., 0.]]])
        self.state = dict(shear_Pa=[[3e5, 4e5], [-4e5, 3e5]], slip_m=[0., 1e-6],
                          dissipated_J_m2=[0., .5])

    def test_partial_replacement(self):
        # First release at fixed motion. The old elastic storage becomes
        # irreversible work once, even on material outside the new mesh.
        state = unload(self.state, 1e12, [5e5]*2, np.zeros((2, 2)))
        row = remap(self.old, self.new[:1], self.axes, self.axes[:1],
                    ["pad", "other"], ["pad"], state, 1e12)
        self.assertIn("unresolved", row)
        self.assertEqual(row["before"]["stored_J"], 0.)
        self.assertAlmostEqual(row["before"]["dissipated_J"], 37.5e-6, places=17)
        for name, value in (("retained", 3.125), ("changed_pair", 15.625), ("outside", 18.75)):
            self.assertAlmostEqual(row[name]["dissipated_J"], value*1.e-6, places=17)
        self.assertEqual(len(row["state"]["slip_m"]), 1)
        self.assertEqual(row["area_residual_m2"], [0., 0.])

    def test_commutes(self):
        def transfer(state):
            return remap(self.old, self.new, self.axes, self.axes[::-1],
                         ["pad"]*2, ["pad"]*2, state, 1e12)
        motion = np.array([.2e-6, -.3e-6])
        direct = transfer(unload(self.state, 1e12, [5e5]*2, self.axes @ motion))
        row = transfer(self.state)
        after = unload(row["state"], 1e12, [5e5]*4, np.array(row["axes"]) @ motion)
        for key in after:
            np.testing.assert_allclose(after[key], direct["state"][key], rtol=1e-13, atol=0.)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            unload(self.state, 1e12, [4e5, 5e5], np.zeros((2, 2)))
