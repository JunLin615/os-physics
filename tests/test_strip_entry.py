import unittest

import numpy as np

from benchmarks.shoe_strip_withdraw import compare
from os_physics.contact_front import integrate


class StripEntry(unittest.TestCase):
    def sample(self, change, history, **options):
        return integrate([[0., 0.], [1., 0.], [0., 1.]], [[0, 1, 2]], [2.]*3,
                         [[change, 0.]]*3, 1., 4., entry=True, history=history, **options)

    def test_affine_closure(self):
        initial = [([-6.]*3, [[0., 0.]]*3)]
        # Touch at 3/4. With trial change 16, the active part is 4,
        # of which 2 is irreversible. Mean cap 1, area .5.
        row = self.sample(16., initial)
        self.assertAlmostEqual(row["force_N"][0], 1.)
        self.assertAlmostEqual(row["loss_J"], .25)
        self.assertAlmostEqual(row["stored_J"], .25)
        # Explicit touch endpoint gives the same result.
        split = self.sample(16., initial+[([0.]*3, [[12., 0.]]*3)])
        np.testing.assert_allclose(row["nodal_loss_J"], split["nodal_loss_J"])

    def test_replay_partial_stick(self):
        initial = [([-6.]*3, [[0., 0.]]*3)]
        initial.append(([2.]*3, [[4., 0.]]*3))
        row = self.sample(3., initial)
        self.assertAlmostEqual(row["force_N"][0], 0.)
        self.assertAlmostEqual(row["loss_J"], 0.)

    def test_previous_step_rule_preserved(self):
        old, new = [compare(steps=1, divisions=1, entry=b) for b in (False, True)]
        self.assertTrue(new["exposure"]["exceeded"])
        self.assertEqual(new["initial_N"], old["initial_N"])
        self.assertLess(new["return_J"], old["return_J"]/2)
