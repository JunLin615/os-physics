import unittest

import numpy as np

from benchmarks.feedback_solid_select import integrate, paths, release, scan


class TransientSelection(unittest.TestCase):
    def test_sourced_and_unforced_modes(self):
        start = np.array([1., 3.])
        final, info = integrate(start, np.diag([2., 8.]), np.diag([4., 2.]),
                                lambda _: np.array([4., 0.]), .3, 7)
        np.testing.assert_allclose(final, [2.-np.exp(-.15), 3.*np.exp(-1.2)], atol=1e-13)
        self.assertLess(info["max_nodal_defect_J"], 1e-13)

    def test_affine_feedback_refines(self):
        errors = []
        for steps in (4, 8, 16):
            final, _ = integrate(np.ones(1), np.eye(1), np.eye(1), lambda x: .5*x, 1., steps)
            errors.append(abs(final[0]-np.exp(-.5)))
        self.assertLess(errors[2], errors[0]/12)

    def test_opposite_departures_and_missing_rank(self):
        result = release(scan(4, 4, 3, (12., 13.)), 3.1, skew=0.)["released"]
        self.assertIn("unresolved", paths(result))
        trace = paths(result, index=0, amplitudes=(-.03, .03), skew=0.,
                      duration=.0002, counts=(4,))
        low, high = trace["rows"]
        self.assertLess(low["peak_K"], trace["peaks_K"][0]-.03)
        self.assertGreater(high["peak_K"], trace["peaks_K"][0]+.03)
        self.assertLess(low["odd_norm_K"], 1e-8)
