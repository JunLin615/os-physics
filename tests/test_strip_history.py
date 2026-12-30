import unittest

import numpy as np

from benchmarks.shoe_strip_reverse import compare
from os_physics.contact_front import integrate


class StripHistory(unittest.TestCase):
    def run_field(self, p, value, **kwargs):
        return integrate([[0., 0.], [1., 0.], [0., 1.]], [[0, 1, 2]], p, [[value, 0.]]*3,
                         1., 1., **kwargs)

    def test_hidden_closed_strip_with_old_slip(self):
        # On x < 1/10 the cap now varies from 2 to 0. Previous cap
        # was 1 everywhere and the drive has returned by 0.5.
        old = [([1.]*3, [[3., 0.]]*3)]
        r = self.run_field([2., -18., 2.], 2.5, history=old, level=5)
        # Integrate min(1/2,2-20x)*(1-x) at x=0, .075, .1.
        from scipy.integrate import quad
        ref = quad(lambda x: min(.5, 2-20*x)*(1-x), 0., .1, points=[.075])[0]
        self.assertAlmostEqual(r["force_N"][0], ref, delta=1e-14)

    def test_open_reset_and_common_offset(self):
        old = [([1.]*3, [[1e20, 0.]]*3)]
        r = self.run_field([2.]*3, 1e20, history=old)
        np.testing.assert_allclose(r["force_N"], [.5, 0.])
        release = old+[([-1.]*3, [[1e20, 0.]]*3)]
        r = self.run_field([2.]*3, 1e20, history=release)
        self.assertEqual(r["force_N"], [0., 0.])
        with self.assertRaisesRegex(ValueError, "history"):
            self.run_field([1.]*3, 0., history=[([1.], [[1., 0.]])])

    def test_balanced_reversal(self):
        row = compare()
        self.assertTrue(row["pair_exceeded"])
        self.assertGreater(row["turn_N"][1], .25)
        self.assertLess(row["final_N"][1], -.4)
        self.assertGreater(row["min_cap_margin_N"], 0.)
        self.assertLess(row["worst_residual_N"], 1e-10)
