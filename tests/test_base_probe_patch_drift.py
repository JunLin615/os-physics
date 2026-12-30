import unittest

import numpy as np

from benchmarks.base_probe_patch_lag import gain_envelope, study


class CalibrationDrift(unittest.TestCase):
    def test_signed_gain_envelope(self):
        y = np.array([-2., -.5, 0., .5, 2.])
        a, b = gain_envelope(y, 1., .2)
        extremes = np.array([(y+t)/g for t in (-1., 1.) for g in (.8, 1.2)])
        np.testing.assert_allclose(a-b, extremes.min(axis=0))
        np.testing.assert_allclose(a+b, extremes.max(axis=0))
        with self.assertRaises(ValueError):
            gain_envelope(y, 1., 1.)

    def test_drift_can_leave_coverage_unresolved(self):
        result = study(1, 1, 9, 10, offset=.03, parts=1, slices=2, gain_drift=.1, clock_drift=.02)
        self.assertTrue(result["unresolved"])
        with self.assertRaises(ValueError):
            study(clock_drift=-1.)
