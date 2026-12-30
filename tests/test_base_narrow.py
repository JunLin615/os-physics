import unittest

import numpy as np

from benchmarks.base_continuous import interval


class NarrowPanel(unittest.TestCase):
    def test_lipschitz_fallback(self):
        # Adjacent floating point cuts leave no representable interior
        # sample. The true apex of this triangle falls in between.
        a = 1.
        b = np.nextafter(a, np.inf)
        def triangle(t):
            return np.maximum(0., np.minimum(t-a, b-t))

        args = [0., a, b, 2.], triangle, [1.], [1.], .5, 5, 0.
        with self.assertRaises(ValueError):
            interval(*args)
        row = interval(*args, narrow_slope=1.)
        self.assertEqual(row["narrow_panels"], 1)
        self.assertEqual(row["narrow_allowance_rad"], b-a)
        lo, hi = row["maximum"]["range_rad"]
        self.assertLessEqual(lo, (b-a)/2)
        self.assertGreaterEqual(hi, (b-a)/2)

    def test_slope_guard(self):
        row = interval([0., .8, 2.], lambda t: t**2, [1.], [1.], .5, 5, 1e-12)
        self.assertGreater(row["slope_bound"], 3.)
