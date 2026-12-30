import unittest
from unittest.mock import patch

from benchmarks.fixture_ramp_gate import mean, split, study


def knot(t, x, v):
    return dict(time_s=t, tilt_nrad=x, tilt_rate_nrad_s=v)


class RampGate(unittest.TestCase):
    def test_clipped_cubic(self):
        def path(n, offset):
            return [knot(t, offset+t**3, 3*t*t) for t in (i/n for i in range(n+1))]
        gate = (.25, .75)
        result = split(path(1, 0.), path(4, 2.), gate)
        self.assertAlmostEqual(result["endpoints_nrad_K"], 2.)
        self.assertAlmostEqual(result["sampling_nrad_K"], 0.)
        self.assertAlmostEqual(result["coarse_nrad_K"], (.75**4-.25**4)/2.)
        self.assertAlmostEqual(result["shared_endpoint_mismatch_nrad_K"], .5)

    def test_hidden_turn(self):
        # Both endpoint slopes vanish, but a piecewise linear speed peaks at two.
        fine = [knot(0., 0., 0.), knot(.5, .5, 2.), knot(1., 1., 0.)]
        result = split(fine[::2], fine, (0., .5))
        self.assertAlmostEqual(result["endpoints_nrad_K"], 0.)
        self.assertAlmostEqual(result["fine_nrad_K"], 1/6)
        self.assertAlmostEqual(result["shared_nrad_K"], 3/16)
        self.assertAlmostEqual(result["sampling_nrad_K"], -1/48)
        self.assertAlmostEqual(result["fine_anchor_minus_hermite_nrad_K"], 0.)

    def test_nonmatching_times(self):
        left = [knot(0., 0., 0.), knot(1., 0., 0.)]
        with self.assertRaises(ValueError):
            split(left, left+[knot(2., 0., 0.)], (0., 1.))
        with self.assertRaises(ValueError):
            mean(left, (0., 1.5))
        with self.assertRaises(ValueError):
            study(levels=1)

    @patch("benchmarks.fixture_ramp_gate.check", return_value={"unresolved": "contact"})
    def test_keep_failure(self, check):
        result = study()
        self.assertEqual(result["failed_steps"], 8)
        self.assertEqual(result["unresolved"], "contact")
        check.assert_called_once()
