import unittest

import numpy as np

from os_physics.contact_front import integrate


class Duffy(unittest.TestCase):
    def setUp(self):
        self.x = [[0., 0.], [1., 0.], [0., 1.]]
        self.f = [[0, 1, 2]]

    def test_affine(self):
        p = [1., 3., -4.]
        trial = np.tile([10., 0.], (3, 1))
        args = (self.x, self.f, p, trial, .2, 2.)
        fine = integrate(*args, duffy_order=5)
        reference = integrate(*args, level=2)
        # Nodal dissipation is cubic. Compare its integral only.
        for key in ("nodal_N", "stored_J", "sliding_m2", "loss_J", "shear_cap_N"):
            np.testing.assert_allclose(fine[key], reference[key], rtol=1e-13)
        without = integrate(*args, duffy_order=5, work=False)
        self.assertEqual(without["nodal_N"], fine["nodal_N"])
        self.assertNotIn("loss_J", without)
        for kw in (dict(duffy_order=1), dict(duffy_order=2, level=1)):
            with self.assertRaises(ValueError):
                integrate(*args, **kw)

    def test_release(self):
        p = [1., 2., 3.]
        trial = np.tile([4., 0.], (3, 1))
        r = integrate(self.x, self.f, [-1.]*3, trial, 1., 1., history=[(p, trial)],
                      release=True, ramp=True, entry=True, duffy_order=2)
        # Unit right triangle, initial energy density p²/2.
        self.assertAlmostEqual(r["opening_loss_J"], 25/24)
        self.assertAlmostEqual(sum(r["nodal_opening_loss_J"]), 25/24)
