import unittest

import numpy as np

from os_physics._embedding import intersections
from os_physics.contact_history import transport


class Intersections(unittest.TestCase):
    def setUp(self):
        self.flat = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
        self.chart = np.stack((self.flat[:, :2], self.flat[:, :2]+2.))
        self.start = np.pad(self.chart, ((0, 0), (0, 0), (0, 1)))

    def move(self, end):
        axes = [np.eye(2)]*2
        state = dict(shear_Pa=[[0., 0.]]*2, slip_m=[0.]*2, dissipated_J_m2=[0.]*2)
        return transport(self.chart, self.chart, self.start, end, axes, axes,
                         ["a", "b"], ["a", "c"], state, 1e12)

    def test_crossing_and_grazing(self):
        vertical = self.flat[:, [0, 2, 1]]+[.25, .25, -.5]
        for other in (vertical, self.flat+[1., 0., 0.], self.flat,
                      .75-self.flat-[0., 0., .75]):
            row = self.move(np.stack((self.flat, other)))
            self.assertIn("changed pair", row["unresolved"])
            self.assertIn("self-intersection", row["unresolved"])
            self.assertEqual(len(row["self_intersections"]["new"]), 1)
        # Coplanar overlapping bounding boxes with no intersection.
        row = self.move(np.stack((self.flat, self.flat+[.6, .6, 0.])))
        self.assertFalse(row["self_intersections"]["new"])

    def test_one_ulp_and_small_gap(self):
        for gap in (np.spacing(1.), -np.spacing(1.)):
            xyz = np.stack((self.flat, self.flat+[1.+gap, 0., 0.]))
            self.assertEqual(bool(intersections(self.chart, xyz, 1e-12)), gap < 0)
        row = self.move(np.stack((self.flat, self.flat+[0., 0., 1e-16])))
        self.assertFalse(row["self_intersections"]["new"])

    def test_fold_onto_neighbor(self):
        self.chart[1] = [[1., 0.], [1., 1.], [0., 1.]]
        self.start = np.pad(self.chart, ((0, 0), (0, 0), (0, 1)))
        end = self.start.copy()
        end[1, 1] = 0.
        row = self.move(end)
        self.assertIn("self-intersection", row["unresolved"])
        self.assertFalse(row["self_intersections"]["old"])

    def test_nearly_coplanar(self):
        xyz = np.stack((self.flat, self.flat))
        xyz[1, :, 2] = [1e-220, -1e-220, 1e-220]
        hit, = intersections(self.chart, xyz, 0.)
        self.assertEqual(hit["xyz_m"][0], .5)
        self.assertEqual(hit["xyz_m"][2], 0.)
