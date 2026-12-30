import unittest

import numpy as np

from benchmarks.shoe_strip_partner import compare
from benchmarks.shoe_strip_traction import Traction
from os_physics.contact_partner import locate


class PartnerTests(unittest.TestCase):
    x = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
    f = [[0, 1, 3], [0, 3, 2]]

    def test_affine_and_boundary(self):
        y = self.x @ [[1., .2], [-.1, .9]]+[.2, .4]
        q = np.array([[.5, .5], [.2, .8], [.7, .1]])
        M, face = locate(self.x, self.f, y, q @ [[1., .2], [-.1, .9]]+[.2, .4])
        np.testing.assert_allclose(M @ self.x, q, atol=1e-15)
        np.testing.assert_array_equal(face, [0, 1, 0])
        for current, point in ((self.x, [[1.2, 0.]]), (-self.x[:, ::-1], q)):
            with self.assertRaises(ValueError):
                locate(self.x, self.f, current, point)

    def test_stick_across_diagonal(self):
        # Move a flat platen 0.02 m. Constant pressure gives a 0.1 m
        # elastic limit. The shoe samples must retain all prior shear.
        law = Traction(self.x, self.f, [[-.01, .99, -1.01, -.01]], 0, .2, 2.)
        x = law.N @ self.x
        seen = []
        for d in (0., .01, .02):
            y = self.x+[d, 0.]
            M, owner = locate(self.x, self.f, y, x)
            t = -law.k*((M-law.N) @ self.x)
            partner = dict(shape=M)
            law.sample(np.ones(len(x)), t, commit=True, partner=partner)
            seen.append(owner)
            np.testing.assert_allclose(partner["shear_Pa"][:, 0], 2*d, atol=1e-15)
        self.assertTrue(np.any(seen[0] != seen[-1]))

    def test_loaded_crossings(self):
        a = compare(0, (0., 20e-6, 0.), True)
        self.assertEqual(a["active_changes"], [3, 3])
        self.assertTrue(a["pair_exceeded"])
        self.assertLess(a["max_force_defect_N"], 1e-11)
        self.assertLess(a["max_shear_replay_Pa"], 1e-7)
        self.assertGreater(abs(a["fixed_N"][1][0]-a["updated_N"][1][0]), .1)

    def test_clipped_force_violates_resultant_cap_at_sparse_rule(self):
        a = compare(0, (0., 20e-6, 0.), True, clip_partner=True)
        self.assertTrue(a["resultant_cap_exceeded"])
        self.assertLess(min(a["cap_margin_N"]), -1.)
        self.assertLess(a["max_force_defect_N"], 1e-11)
        for check, force in zip(a["clipped"], a["updated_N"]):
            self.assertAlmostEqual(check["compression_N"], -force[0], delta=1e-12)
            self.assertGreater(check["uncovered_m2"], 0.)
