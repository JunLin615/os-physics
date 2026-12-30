import unittest

import numpy as np

from os_physics.contact_partner import normal


class ProjectedNormal(unittest.TestCase):
    yz = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
    left = [[0, 1, 3], [0, 3, 2]]
    right = [[0, 1, 2], [1, 3, 2]]

    def test_stretched_shifted_ramp(self):
        # Double shoe width. Platen covers y from 0.5 to 1.5.
        # Penetration y-1 on this footprint, load per reference area.
        a = np.column_stack([2*self.yz[:, 0]-1., 2*self.yz[:, 0], self.yz[:, 1]])
        b = np.column_stack([np.zeros(4), self.yz+[.5, 0.]])
        r = normal(self.yz, self.left, a, self.right, b, 16.)
        self.assertAlmostEqual(r["uncovered_m2"], .5)
        self.assertAlmostEqual(r["active_m2"], .25)
        self.assertAlmostEqual(r["compression_N"], 1.)
        for x, key in ((a, "shoe_N"), (b, "platen_N")):
            self.assertAlmostEqual(sum(r[key]), 1.)
            np.testing.assert_allclose(x[:, 1:].T @ r[key], [4/3, .5], atol=1e-14)

    def test_full_exit_and_reversed_chart(self):
        a = np.column_stack([np.ones(4), self.yz])
        r = normal(self.yz, self.left, a, self.right, a+[-1., 1., 0.], 1.)
        self.assertEqual(r["uncovered_m2"], 1.)
        self.assertEqual(r["compression_N"], 0.)
        with self.assertRaises(ValueError):
            normal(self.yz, self.left, a, self.right, a[:, ::-1], 1.)
