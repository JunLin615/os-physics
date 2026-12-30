import unittest

import numpy as np

from benchmarks.shoe_drive_events import ramp
from benchmarks.shoe_drive_rates import segment
from benchmarks.shoe_unload import equivalent


class Rates(unittest.TestCase):
    def test_load_transfer(self):
        args = ([[5e6, 1e6], [-5e6, 2e6]], [5e-5]*2, 0., .001, 1e8)
        row = segment(*args, initial_Pa=[5e5, 2e5])
        np.testing.assert_allclose([s["end_s"] for s in row["intervals"]],
                                   np.array([.25, 5/14, .5, 1.])*.001)
        np.testing.assert_allclose(row["shear_Pa"], [0., 3e5])
        self.assertAlmostEqual(row["dissipated_J"], 1e-5, delta=1e-18)
        self.assertLess(abs(row["residual_J"]), 1e-18)
        failed = segment(*args, initial_Pa=[5e5, 2e5], limit=2)
        self.assertIn("unresolved", failed)
        self.assertEqual(len(failed["intervals"]), 2)

    def test_reverse(self):
        p, a, q = [2e6, 1e6, 1e6], [1e-5]*3, [4e5, -2e5, -2e5]
        ref = ramp(p, a, -2e-6, .01, 1e8, initial_Pa=q)
        row = segment([p, p], a, -2e-6, .01, 1e8, initial_Pa=q)
        for key in ("drive_work_J", "dissipated_J"):
            self.assertAlmostEqual(row[key], ref[key], delta=1e-18)
        np.testing.assert_allclose(row["shear_Pa"], ref["shear_Pa"])

    def test_random_single(self):
        rng = np.random.default_rng(34)
        for _ in range(80):
            p = rng.uniform(-1e6, 1e6, 2)
            d = rng.uniform(-1e-6, 1e-6)
            k = 10**rng.uniform(5, 9)
            ref = equivalent(p, 1e-4, [0., d], [0., 1.], k)
            row = segment(p[:, None], [1e-4], d, 1., k)
            self.assertAlmostEqual(row["dissipated_J"], ref["dissipated_J"], delta=1e-17)
            self.assertLess(abs(row["residual_J"]), 1e-17)
