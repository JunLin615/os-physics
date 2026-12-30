import unittest

import numpy as np

from os_physics.contact_history import replace_after_release, remap


class Replacement(unittest.TestCase):
    def setUp(self):
        xy = .01*np.array([[0, 0], [1, 0], [1, 1], [0, 1]])
        self.old = xy[[[0, 1, 2], [0, 2, 3]]]
        self.new = xy[[[1, 2, 3], [1, 3, 0]]]
        self.axes = np.array([np.eye(2), [[0., 1.], [-1., 0.]]])
        self.state = dict(shear_Pa=[[3e5, 4e5], [4e5, -3e5]], slip_m=[0., 1e-6],
                          dissipated_J_m2=[0., .5])

    def replace(self, pairs, d=0., cap=5e5):
        return replace_after_release(self.old, self.new[:len(pairs)], self.axes,
                                     self.axes[::-1][:len(pairs)], ["old"]*2, pairs,
                                     self.state, 1e12, [cap]*2, self.axes @ [d*.6, d*.8])

    def test_selective_release(self):
        row = self.replace(["old", "fresh"])
        self.assertNotIn("unresolved", row)
        self.assertIn("unresolved", row["partition"])
        self.assertAlmostEqual(row["release_J"], 6.25e-6, delta=1e-18)
        self.assertAlmostEqual(sum(a["prior_J"] for a in row["archive"]), 12.5e-6, delta=1e-18)
        r = row["restart"]
        check = remap(r["triangles_m"], self.new, r["axes"], self.axes,
                      r["pairs"], ["old", "fresh"], r["state"], 1e12)
        self.assertNotIn("unresolved", check)
        self.assertAlmostEqual(check["before"]["stored_J"], 6.25e-6, delta=1e-18)
        self.assertAlmostEqual(check["before"]["dissipated_J"], 12.5e-6, delta=1e-18)
        np.testing.assert_allclose(check["before"]["force_N"], [15., 20.])

    def test_affine_paths_and_large_archive(self):
        self.state["dissipated_J_m2"] = [1e18]*2
        for d, work in ((.5e-6, 0.), (-.5e-6, 25e-6)):
            row = self.replace(["new"]*2, d)
            self.assertAlmostEqual(row["release_J"], work, delta=1e-18)
            self.assertEqual(row["restart"]["state"]["slip_m"], [0.]*4)
        with self.assertRaisesRegex(ValueError, "cap"):
            self.replace(["new"]*2, cap=4e5)

    def test_uncovered(self):
        row = self.replace(["fresh"])
        self.assertIn("unresolved", row)
        self.assertNotIn("restart", row)
        self.assertAlmostEqual(row["old"]["uncovered_m2"], 5.e-5)
        self.assertEqual(row["new"]["uncovered_faces"], [])
