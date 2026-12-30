import unittest

import numpy as np

from benchmarks.shoe_shear_strip import reference
from benchmarks.shoe_strip_balance import stroke
from benchmarks.shoe_strip_load import compare
from benchmarks.shoe_strip_local import _project


class StripLoad(unittest.TestCase):
    def test_graded_fixed_face(self):
        r, = stroke([0.], fixed=True, shape=[2, 3, 2], level=3,
                    axis_fractions=dict(y=[0., .05, .2, 1.], z=[0., .4, 1.]))
        np.testing.assert_allclose(r["force_N"], [-2.5, *reference()], atol=2e-9, rtol=0.)
        self.assertAlmostEqual(r["shear"]["closed_m2"], 1e-5, delta=1e-18)
        local = _project(r, 32, 24, .001)
        self.assertAlmostEqual(local["energy_J"], r["shear"]["loss_J"], delta=1e-15)

    def test_aspect_ratio(self):
        a = compare([2, 2, 1])
        b = compare([4, 2, 1])
        for r in (a, b):
            self.assertGreater(r["margin_N"], 0.)
            self.assertTrue(r["pair_exceeded"])
            self.assertLess(r["residual_N"], 1e-10)
        self.assertLess(b["energy_J"], a["energy_J"])
