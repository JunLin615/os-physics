import unittest

import numpy as np

from benchmarks.shoe_strip_release import compare
from os_physics.contact_front import integrate


class StripRelease(unittest.TestCase):
    def sample(self, end, change=0., **options):
        return integrate([[0., 0.], [1., 0.], [0., 1.]], [[0, 1, 2]], end,
                         [[2.+change, 0.]]*3, 1., 4., release=True,
                         history=[([2.]*3, [[2., 0.]]*3)], **options)

    def test_zero_and_partial(self):
        # Stored density 2²/(2*4)=.5. Zero travel releases this
        # throughout the newly open region, without contribution elsewhere.
        full = self.sample([0.]*3)
        partial = self.sample([-1., 1., 1.])
        self.assertAlmostEqual(full["opening_loss_J"], .25)
        np.testing.assert_allclose(full["nodal_opening_loss_J"], 1/12)
        self.assertAlmostEqual(partial["opened_m2"], .125)
        self.assertAlmostEqual(partial["opening_loss_J"], .0625)

    def test_stop_at_opening(self):
        # Half the change occurs before opening. Additional slip .5 m,
        # mean traction 1 Pa, over .5 m². A reverse stroke unloads elastically.
        self.assertAlmostEqual(self.sample([-2.]*3, 4.)["opening_loss_J"], .5)
        self.assertAlmostEqual(self.sample([-2.]*3, -4.)["opening_loss_J"], 0.)
        with self.assertRaisesRegex(ValueError, "affine trial"):
            self.sample([-2.]*3, directions=8)

    def test_shoe(self):
        r = compare()
        self.assertTrue(r["pair_exceeded"])
        self.assertEqual(r["endpoint_J"], 0.)
        self.assertGreater(r["opening_J"], r["initial_J"])
        self.assertAlmostEqual(r["opened_m2"], r["initial_m2"], delta=1e-17)
