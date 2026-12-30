import unittest

import numpy as np

from os_physics.contact_history import transport


class Transport(unittest.TestCase):
    def setUp(self):
        xy = .01*np.array([[0, 0], [1, 0], [1, 1], [0, 1]])
        self.old = xy[[[0, 1, 2], [0, 2, 3]]]
        self.new = xy[[[1, 2, 3], [1, 3, 0]]]
        self.start = np.pad(self.old, ((0, 0), (0, 0), (0, 1)))
        self.end = np.pad(self.new, ((0, 0), (0, 0), (0, 1)))
        self.a = np.array([np.eye(2)]*2)
        self.b = np.array([[[.6, .8], [-.8, .6]], [[-1., 0.], [0., -1.]]])
        self.state = dict(shear_Pa=[[3e5, 4e5]]*2, slip_m=[0., 1.e-6],
                          dissipated_J_m2=[0., .5])

    def move(self, xyz, pairs=("p", "p")):
        return transport(self.old, self.new, self.start, xyz, self.a, self.b,
                         ["p"]*2, pairs, self.state, 1.e12)

    def test_spin_and_flip(self):
        # Both in-plane spin (unchanged normal) and antipodal normals
        # have unique answers because material directions are supplied.
        for R in (np.array([[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]]),
                  np.diag([1., -1., -1.])):
            row = self.move(self.end @ R+[.1, .2, .3])
            np.testing.assert_allclose(row["retained_new_force_xyz_N"], np.array([30., 40., 0.]) @ R)
            np.testing.assert_allclose(row["retained_old_force_xyz_N"], [30., 40., 0.])
            self.assertAlmostEqual(row["retained"]["stored_J"], 12.5e-6, places=16)
            self.assertAlmostEqual(row["retained"]["dissipated_J"], 25e-6, places=16)
            self.assertNotIn("unresolved", row)

    def test_fold_and_return(self):
        # Fold the upper half by 90 degrees around x+y=.01.
        xyz = self.end.copy()
        xyz[0, 1] = [.005, .005, .005*np.sqrt(2)]
        row = self.move(xyz)
        for j, shear in zip(row["target"], row["shear_xyz_Pa"]):
            expected = [-.5, .5, 3.5*np.sqrt(2)] if j == 0 else [3., 4., 0.]
            np.testing.assert_allclose(np.array(shear)/1.e5, expected)
        restored = transport(row["triangles_m"], self.old, row["triangles_xyz_m"],
                             self.start, row["axes"], self.a, row["pairs"], ["p"]*2,
                             row["state"], 1.e12)
        self.assertNotIn("unresolved", restored)
        np.testing.assert_allclose(restored["retained_new_force_xyz_N"], [30., 40., 0.])
        self.assertAlmostEqual(restored["retained"]["slip_m3"], 5.e-11, places=20)

    def test_changed_or_stretched(self):
        row = self.move(self.end, ("x", "x"))
        self.assertIn("unresolved", row)
        self.assertEqual(row["shear_xyz_Pa"], [])
        self.assertEqual([s["slip_m"] for s in row["excluded"]], [0., 1.e-6])
        with self.assertRaisesRegex(ValueError, "stretch"):
            self.move(1.01*self.end)
