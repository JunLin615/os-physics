import unittest

import numpy as np

from benchmarks.base_probe_gate_holdout import study
from os_physics.base_probes import _lagged_transient


class FilteredTail(unittest.TestCase):
    def test_kernel_before_and_at_opening(self):
        # a=1, b=2, tau=1, a unit first primitive and second primitive.
        # Before opening the two initial terms cancel. At opening their
        # sum is -1. Knots at or after closure contribute no overlap.
        knots = np.array([0., 1., 2., 3.])
        values = np.ones((4, 1))
        original = np.array([[10.], [10.], [0.], [0.]])
        extra, radius = _lagged_transient(1., 2., knots, 1., values, values, values, original)
        self.assertAlmostEqual(extra, -1.)
        peak = 1.-np.exp(-1.)
        self.assertAlmostEqual(radius, 2+2*peak-peak*np.exp(-1.)+1+peak)

    def test_registered_windows(self):
        result = study()
        for key in ("affine", "lag"):
            self.assertTrue(all(result[key]["covered"]))
            self.assertFalse(any(result[key]["sign_resolved"]))
        old, new = (np.array(result[key]["remainder_m"]) for key in ("affine", "lag"))
        self.assertTrue(np.all(new[:3] < old[:3]))
        np.testing.assert_array_equal(new[3:], old[3:])
        self.assertLess(np.max(np.abs(result["prediction_minus_residues_m"])), 1e-16)
