from importlib.util import find_spec
import unittest

import numpy as np

from benchmarks.base_matched import matched, study, real


class SameSchedule(unittest.TestCase):
    def test_positive_slope(self):
        # Equal slopes leave only the middle rate in the difference.
        row = matched([0., .03], lambda t: t, lambda t: t, slabs=32)
        self.assertFalse(row["first_decreasing"])
        for key, exact in (("minimum", -.008016), ("maximum", -.007984)):
            lo, hi = row[key]["range_rad"]
            self.assertLessEqual(lo, exact)
            self.assertGreaterEqual(hi, exact)
            self.assertLess(hi-lo, .000064)
            self.assertAlmostEqual(row[key]["witness_rad"], exact, places=14)

    def test_interior_peak(self):
        # No edge can achieve this feasible nominal pair.
        row = matched([0., .03], lambda t: -(t-.0065)**2,
                      lambda t: (t-.0145)**2, slabs=8)
        lo, hi = row["maximum"]["range_rad"]
        self.assertLess(row["maximum"]["witness_rad"], -1e-11)
        self.assertLess(lo, 0.)
        self.assertGreaterEqual(hi, 0.)
        with self.assertRaises(ValueError):
            matched([0., .03], lambda t: t, lambda t: t, slabs=0)

    @unittest.skipUnless(find_spec("skfem") and np.finfo(real).nmant > 52,
                         "requires scikit-fem and extended precision")
    def test_repeated_mesh(self):
        row = study((1, 1, 1), (1, 1, 1), slabs=4)
        for key in ("minimum", "maximum"):
            lo, hi = row[key]["range_rad"]
            self.assertLessEqual(lo, 0.)
            self.assertGreaterEqual(hi, 0.)
            self.assertEqual(row[key]["taylor_rad"], 0.)
