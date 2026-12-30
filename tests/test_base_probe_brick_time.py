import unittest

from mpmath import mp
import numpy as np

from benchmarks.base_probe_brick_time import check, correction


class BrickTime(unittest.TestCase):
    def test_ramp_and_intercept(self):
        ctx = mp.clone()
        ctx.dps = 40
        # Sensor equation y'+2y=2(3t-5), y(0)=0.
        windows = [[0., .5], [.5, 1.]]
        values = correction(ctx, windows, [.5, 1.], .5, np.array([1.]),
                            np.array([[3.]]), np.array([[5.]]))
        early, late = values
        self.assertEqual(early, 0.)
        expected = 2*ctx.quad(lambda t: 3*t-6.5+6.5*ctx.exp(-2*t), [0, .5])
        self.assertLess(abs(late-expected), ctx.mpf("1e-35"))

    def test_grid_and_shifted_endpoints(self):
        for endpoint in (0., 5e-7, -5e-7):
            row = check(1, 9, digits=30, per_ms=10, offset=.03, endpoint=endpoint)
            self.assertEqual(len(row["rows"]), 6)
            for trial in row["rows"]:
                self.assertLess(abs(trial["corrected_error_m"]), 1e-14)
                if not endpoint:
                    self.assertLess(abs(trial["grid_corrected_error_m"]), 1e-14)
                else:
                    self.assertNotIn("grid_corrected_error_m", trial)
        with self.assertRaises(ValueError):
            check(1, 9, endpoint=-.004)
