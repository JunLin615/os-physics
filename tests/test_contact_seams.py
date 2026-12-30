import unittest

import numpy as np

from os_physics.contact_history import transport


class Seams(unittest.TestCase):
    def setUp(self):
        # The upper edge of the large triangle contains the midpoint
        # vertex of a smaller one. No vertex indices or endpoints coincide.
        self.xy = .01*np.array([[[0, 0], [0, -1], [1, 0]],
                                [[.25, 0], [.5, 0], [.5, .25]]])
        self.xyz = np.pad(self.xy, ((0, 0), (0, 0), (0, 1)))

    def move(self, start, end, **kw):
        axes = [np.eye(2)]*2
        state = dict(shear_Pa=[[1., 2.]]*2, slip_m=[0.]*2, dissipated_J_m2=[0.]*2)
        return transport(self.xy, self.xy, start, end, axes, axes, ["a", "b"],
                         ["a", "c"], state, 1e12, **kw)

    def test_hanging_fold(self):
        xyz = self.xyz.copy()
        xyz[1, 2] = [.005, 0., .0025]
        row = self.move(self.xyz, xyz)
        self.assertEqual(row["seams"]["new"]["vertex_edge_checks"], 2)
        self.assertAlmostEqual(row["seams"]["new"]["max_gap_m"], 0., delta=2e-18)
        self.assertIn("unresolved", row)
        xyz[1, :, 2] += 1e-6
        for side, args in (("old", (xyz, self.xyz)), ("new", (self.xyz, xyz))):
            with self.assertRaisesRegex(ValueError, side+" embedding discontinuity"):
                self.move(*args)

    def test_tolerance_and_disconnected(self):
        xyz = self.xyz.copy()
        xyz[1, :, 2] += 5.e-13
        row = self.move(self.xyz, xyz)
        self.assertAlmostEqual(row["seams"]["new"]["max_gap_m"], 5.e-13, delta=2e-18)
        with self.assertRaisesRegex(ValueError, "discontinuity"):
            self.move(self.xyz, xyz, seam_tolerance_m=4.e-13)
        for tol in (-1., np.inf, np.nan):
            with self.assertRaisesRegex(ValueError, "seam_tolerance_m"):
                self.move(self.xyz, xyz, seam_tolerance_m=tol)
        self.xy[1, :, 1] += .001
        xyz[1, :, 2] += 1.
        self.assertEqual(self.move(self.xyz, xyz)["seams"]["new"]["vertex_edge_checks"], 0)
