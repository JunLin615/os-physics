import unittest

import numpy as np

from benchmarks.shoe_strip_balance import stroke
from benchmarks.shoe_strip_factor import _prolong, _strip, compare


class Factor(unittest.TestCase):
    def test_trace_and_readout(self):
        old = stroke([.16e-6], fixed=True, ramp=True, entry=True, durations_s=[.001])
        fine, = _prolong(old, 2)
        self.assertAlmostEqual(_strip(fine, .001), _strip(old[0], .001), delta=1e-18)
        # Fixed platen pressure is affine. Check the transferred signed
        # values over open and closed nodes against direct assembly.
        direct, = stroke([.16e-6], 2, fixed=True)
        np.testing.assert_allclose(fine["signed_Pa"], direct["signed_Pa"], atol=1e-8)
        with self.assertRaises(ValueError):
            _prolong(old, 0)

    def test_independent_temperature(self):
        r = compare(fixed=True)
        self.assertAlmostEqual(r["changes"]["return_J"]["thermal"], 0., delta=1e-20)
        self.assertAlmostEqual(r["changes"]["shear_z_N"]["thermal"], 0., delta=1e-13)
        self.assertGreater(r["changes"]["strip_K"]["thermal"], 0.)
        for row in r["by_thermal_mechanical"]:
            for case in row:
                self.assertLess(abs(case["remap_defect_J"]), 1e-18)
