from fractions import Fraction as F
import unittest

from benchmarks.panel_joint_readout import (
    calibration_clock_errors, calibration_slopes, causal_costs, clock_displacement,
)


class ClockDrift(unittest.TestCase):
    def test_timing_envelope_grows_with_age_of_experiment(self):
        # Integrate |rate error| <= 1/8 + t/16 even for reversed intervals.
        for a, b in ((1, 3), (3, 1)):
            self.assertEqual(clock_displacement(a, b, F(1, 8), F(1, 16)), F(1, 2))
        for args in ((0, 2, .5, .25), (0, 1, 0, -1), (-1, 0, 0, .25)):
            with self.assertRaises(ValueError):
                clock_displacement(*args)

    def test_delayed_calibration_step_does_not_restart_clock(self):
        fit = dict(depth_contrast=.51)
        r, = calibration_clock_errors([fit], 0., drift=1.)
        slope = calibration_slopes(.51)["solid"]
        self.assertEqual(r["switch"][0], F(.1)**2/2*slope)
        # Integral over [0,.2] plus integral over [.1,.2].
        self.assertEqual(r["final"][0], 7*r["switch"][0])

    def test_pulse_prefix_bound_and_future_cutoff(self):
        timing = dict(jump_s=1, cutoff_s=3)
        costs = causal_costs([2], timing, 0., 0., [0]*5, 0, clock_drift=.25)
        self.assertEqual(costs, [F(1000, 41)])
        with self.assertRaises(ValueError):
            causal_costs([2], timing, 0., 0., [0]*5, 0, clock_drift=.35)
