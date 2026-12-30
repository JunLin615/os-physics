import unittest

import numpy as np

from benchmarks.base_probe_patch_lag import problem, ritz_grid, study


class LagBand(unittest.TestCase):
    def test_interpolation_across_lags(self):
        data = problem(1, (.07, .09, .05, .07), (0., 0.))
        dt = .0001
        offsets = dt*np.arange(-20, 701)
        a, b = .0049, .0051
        left, clock = ritz_grid(data, offsets, 10, a)
        right, _ = ritz_grid(data, offsets, 10, b)
        actual, _ = ritz_grid(data, offsets, 10, (a+b)/2)
        bound = 2*clock*((b-a)/dt)**2
        self.assertTrue(np.all(abs(actual-(left+right)/2) <= bound))

    def test_surviving_slices_and_crop(self):
        report = study(1, 1, 9, 10, offset=.03, tolerance=.01, parts=2, slices=3)
        self.assertEqual(len(report["unresolved"]), 6)
        for trial in report["unresolved"]:
            np.testing.assert_allclose(trial["outer_delay_s"], [[.018, .05]])
        with self.assertRaises(ValueError):
            study(parts=0)
