import unittest

import numpy as np

from benchmarks.fixture_impulse_heat import moving_robin
from benchmarks.fixture_live import study, transient
from benchmarks.fixture_transfer import SIZE


class Moving(unittest.TestCase):
    def test_affine_temperature_and_quadratic_compression(self):
        # p = s² nm, pressure conductance = 400*s² W/m²/K
        ones = np.ones((3, 5))
        zero = 0.*ones
        a, b = moving_robin(zero, ones, zero, 1., (10, 2, 1), 2)
        scale = 400*SIZE[0]*SIZE[1]/10
        self.assertAlmostEqual(a.sum()/scale, 1/12)
        self.assertAlmostEqual(b.sum()/scale, 1/4)
        self.assertLess(np.max(np.abs((a-a.T).toarray())), 1.e-14)
        old, new = moving_robin(-ones, -ones, zero, 1., (10, 2, 1), 2)
        self.assertEqual(old.nnz+new.nnz, 0)

    def test_live_and_failed_step(self):
        source = study("P1", trilinear=True, include_temperature=True, depth=0)
        opts = dict(density=2700., mass="consistent", heat_order=2)
        run = transient(source, 1, 6.e-6, heat_depth=5, **opts)
        self.assertLess(run["history"][-1]["residual_W"], 1.e-10)
        self.assertLess(run["shoe_heat"]["lower_J"], run["moving_heat_J"])
        self.assertGreater(run["shoe_heat"]["upper_J"], run["moving_heat_J"])
        self.assertGreater(abs(run["shoe_heat"]["endpoint_J"]-run["moving_heat_J"]), 1.e-15)
        failed = transient(source, 1, 6.e-6, max_iterations=1, tolerance_K=1., **opts)
        self.assertIn("unresolved", failed)
        self.assertNotIn("moving_heat_J", failed)
        with self.assertRaises(ValueError):
            transient(source, 1, frozen=True, **opts)
