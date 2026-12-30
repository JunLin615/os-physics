import unittest

import numpy as np

from benchmarks.base_shutter import endpoint_time, adjust_rate_time


class EndDiscrepancy(unittest.TestCase):
    def test_corner_and_scale(self):
        times = np.array([0., .4, 1.])
        centers = [.35, .55]
        width = .2

        def exact(t):
            return np.maximum(t-.4, 0.)**3

        def modal(t):
            return exact(t), np.zeros(2)

        # A linear primitive error gives a constant mean error for
        # every gate, including any crossing of the ramp boundary.
        history = times, lambda t: exact(t)+.003*(t-.45)
        result = endpoint_time(history, centers, width, 100000., times, modal, 1e-14)
        self.assertAlmostEqual(result["minimum_width_s"], .18)
        for edge, pair in zip(result["endpoints"], ([.24, .46], [.44, .66])):
            np.testing.assert_allclose(edge["window_s"], pair)
            self.assertAlmostEqual(edge["bound_rad"], .003*.21/.18, places=12)
        report = {k: dict(range_rad=[0., 1.], independent_range_rad=[-1., 2.])
                  for k in ("minimum", "maximum")}
        adjust_rate_time(report, [result]*2)
        self.assertAlmostEqual(report["maximum"]["independent_time_adjusted_rad"][1],
                               2+4*.003*.21/.18, places=12)
        with self.assertRaises(ValueError):
            endpoint_time(history, [0., .2], width, 100000., times, modal, 1e-14)
