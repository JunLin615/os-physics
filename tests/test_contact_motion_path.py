import unittest

import numpy as np

from os_physics.contact_history import transport


class Translation(unittest.TestCase):
    def setUp(self):
        flat = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
        self.chart = np.stack([flat[:, :2], flat[:, :2]+3])
        self.start = np.stack([flat, flat])
        self.end = self.start.copy()

    def move(self, new=None):
        axes = [np.eye(2)]*2
        state = dict(shear_Pa=[[0., 0.]]*2, slip_m=[0.]*2, dissipated_J_m2=[0.]*2)
        return transport(self.chart, self.chart if new is None else new,
                         self.start, self.end, axes, axes, ["a", "b"], ["a", "c"],
                         state, 1e12, check_translation=True)

    def test_unsampled_instant(self):
        self.start[1, :, 2] = 1.
        self.end[1, :, 2] = -2.
        row = self.move()
        self.assertFalse(any(row["self_intersections"].values()))
        self.assertIn("changed pair", row["unresolved"])
        self.assertIn("translation contact", row["unresolved"])
        self.assertEqual(row["translation_contacts"][0]["fractions"], ["1/3", "1/3"])

    def test_coplanar_relative_motion_and_near_miss(self):
        self.start[1, :, 0] -= 2.
        self.end[0, :, 0] -= 3.
        self.assertEqual(self.move()["translation_contacts"][0]["fractions"], ["1/5", "3/5"])
        self.start[1, :, 1] += 1.
        self.end[1, :, 1] += 1.
        self.assertEqual(self.move()["translation_contacts"][0]["fractions"], ["1/5", "2/5"])
        for xyz in (self.start, self.end):
            xyz[1, :, 1] = 3.-xyz[1, :, 1]
        self.assertEqual(self.move()["translation_contacts"][0]["fractions"], ["2/5", "2/5"])
        self.start[1, :, 2] = self.end[1, :, 2] = 1e-200
        self.assertFalse(self.move()["translation_contacts"])

    def test_crossing_planes_and_reversal(self):
        self.start[1] = self.start[1][:, [2, 0, 1]]+[-1., .25, -.5]
        self.end[1] = self.start[1]+[3., 0., 0.]
        self.assertEqual(self.move()["translation_contacts"][0]["fractions"], ["1/3", "7/12"])
        self.start, self.end = self.end, self.start
        self.assertEqual(self.move()["translation_contacts"][0]["fractions"], ["5/12", "2/3"])

    def test_common_motion_and_unsupported_paths(self):
        self.end += 3.
        row = self.move()
        self.assertFalse(row["translation_contacts"])
        self.assertIn("self-intersection", row["unresolved"])
        with self.assertRaisesRegex(ValueError, "identical"):
            self.move(self.chart[::-1])
        self.end[1] = self.end[1][:, [2, 0, 1]]
        with self.assertRaisesRegex(ValueError, "translation"):
            self.move()
