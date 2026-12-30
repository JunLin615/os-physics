import unittest

import numpy as np

from benchmarks.base_probe_gate_holdout import study
from benchmarks.base_probe_ritz_time import reference
from os_physics.base_probes import _lagged_transient, _tail_correction


class FilteredTail(unittest.TestCase):
    def test_kernel_before_and_at_opening(self):
        # a=1, b=2, tau=1, a unit first primitive and second primitive.
        # Before opening the two initial terms cancel. At opening their
        # sum is -1. Knots at or after closure contribute no overlap.
        knots = np.array([0., 1., 2., 3.])
        values = np.ones((4, 1))
        original = np.array([[10.], [10.], [0.], [0.]])
        extra, radius = _lagged_transient(1., 2., knots, 1., values, values, values, original)
        self.assertAlmostEqual(extra.sum(), -1.)
        peak = 1.-np.exp(-1.)
        self.assertAlmostEqual(radius.sum(), 2+2*peak-peak*np.exp(-1.)+1+peak)

    def test_mixed_damping_and_repeated_poles(self):
        times = np.array([0., .05, .2, 6.])
        windows = np.array([[0., .01], [.05, .5], [5., np.nextafter(5., 6.)]])
        f = np.array([[.2], [-.9], [.1], [.3]])
        for damping in (0., 2., np.nextafter(4., 0.), 4., 5.):
            # The lag coincides with the double pole at critical damping.
            d, square, signed = np.array([damping]), np.array([4.]), np.array([-1.])
            row = _tail_correction(windows, times, f, square, d, signed, .5)
            means = np.array(reference(square, signed, f, times, .5, windows.ravel(),
                                       70, decay=d), float)
            error = abs(means-row["decay_correction_m"])
            self.assertTrue(np.all(error <= row["decay_remainder_m"]))
            refined = abs(means-row["envelope_correction_m"])
            self.assertTrue(np.all(refined <= row["envelope_remainder_m"]))
            grouped = abs(means-row["coherent_correction_m"])
            self.assertTrue(np.all(grouped <= row["coherent_remainder_m"]))
            if damping >= 4:
                self.assertEqual(row["decay_correction_m"], row["lag_correction_m"])
                self.assertEqual(row["decay_remainder_m"], row["lag_remainder_m"])

    def test_registered_windows(self):
        result = study()
        for key in ("affine", "lag"):
            self.assertTrue(all(result[key]["covered"]))
            self.assertFalse(any(result[key]["sign_resolved"]))
        old, new = (np.array(result[key]["remainder_m"]) for key in ("affine", "lag"))
        self.assertTrue(np.all(new[:3] < old[:3]))
        np.testing.assert_array_equal(new[3:], old[3:])
        decay = result["decay"]
        self.assertTrue(all(decay["covered"]))
        self.assertEqual(decay["sign_resolved"], [False, False, True, False, True])
        self.assertTrue(np.all(decay["remainder_m"] < new))
        envelope = result["envelope"]
        self.assertTrue(all(envelope["covered"]))
        self.assertLess(envelope["remainder_m"][3], 18e-12)
        coherent = result["coherent"]
        self.assertTrue(all(coherent["covered"]))
        self.assertTrue(np.all(np.array(coherent["remainder_m"]) < envelope["remainder_m"]))
        self.assertEqual(coherent["sign_resolved"], [True, False, True, False, True])
        self.assertLess(np.max(np.abs(result["prediction_minus_residues_m"])), 1e-16)
