import unittest
from unittest.mock import patch

from benchmarks.fixture_pulse_exposure import study, window


def trace(times, offset, slope, half):
    return [dict(time_s=t, tilt_nrad=offset+t*(slope+t*half),
                 tilt_rate_nrad_s=slope+2*half*t) for t in times]


class PulseExposure(unittest.TestCase):
    def test_interior_maximum_of_difference(self):
        # Both growing signals reach their maxima at the end, but the
        # interaction 2t-t² peaks inside the unsynchronized intervals.
        traces = dict(base=trace([0, 2], 0, 0, 0),
                      time=trace([0, .8, 2], 0, 0, 1),
                      space=trace([0, .25, 2], 1, 0, 0),
                      both=trace([0, 1.3, 2], 1, 2, 0))
        r = window(traces, .5, 1.75)
        self.assertAlmostEqual(r["max_nrad"], 1.)
        self.assertAlmostEqual(r["min_nrad"], .4375)
        self.assertAlmostEqual(r["mean_nrad"], 1-(.75**3+.5**3)/3/1.25)
        self.assertAlmostEqual(r["mean_closure_nrad"], 0.)
        with self.assertRaises(ValueError):
            window(traces, 0., 3.)

    def test_both_limits_of_mismatched_anchor(self):
        traces = {k: trace([0., 1., 2.], 0, 0, 0) for k in ("base", "space", "time", "both")}
        traces["base"][1]["tilt_nrad"] = 1.
        r = window(traces, .5, 1.5)
        self.assertEqual(r["min_nrad"], 0.)
        self.assertEqual(r["max_nrad"], 1.)
        self.assertEqual(r["mean_nrad"], .5)
        self.assertEqual(r["components"]["base"]["endpoint_mismatch_nrad"], 1.)

    @patch("benchmarks.fixture_pulse_exposure.cross", return_value=dict(unresolved="iteration"))
    def test_no_partial_gate(self, _):
        self.assertEqual(study("thermal_plane", [(0., 1.)]), dict(unresolved="iteration"))
