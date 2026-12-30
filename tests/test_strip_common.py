import unittest

import numpy as np

from benchmarks.shoe_strip_common import compare, _interpolate


class Common(unittest.TestCase):
    def test_bin_placement(self):
        rows = [dict(signed_Pa=[v], trial_Pa=[[v, -v]]) for v in (-1., 1., 3., 7.)]
        p, trial = _interpolate(rows, 4)
        np.testing.assert_array_equal(p[:, 0], [-1., 1., 2., 3., 5., 7.])
        np.testing.assert_array_equal(p, -trial[:, :, 1])

    def test_duplicate(self):
        r = compare(1, 1, bins=2)
        self.assertFalse(r["pair_exceeded"])
        self.assertGreater(r["energy_J"][0], 0.)
        for v in r["change"].values():
            self.assertLess(max(abs(x) for x in v.values()), 1e-18)
        with self.assertRaises(ValueError):
            compare(1, 3, bins=4)
