from fractions import Fraction as F
import unittest

from benchmarks.panel_fraction_readout import constraints
from benchmarks.panel_joint_readout import calibration_clock_errors, calibration_slopes


class CalibrationClock(unittest.TestCase):
    def test_duration_and_channel(self):
        fit = dict(depth_contrast=.51)
        slope = calibration_slopes(.51)
        r, = calibration_clock_errors([fit], F(1, 8))
        for i, k in enumerate(("solid", "bead", "rejected")):
            self.assertEqual(r["final"][i], F(.1)*3*slope[k]/8)
            self.assertEqual(r["cooling"][i], F(.02)*3*slope[k]/8)
            self.assertEqual(r["short"][i], r["cooling"][i]/3)
        with self.assertRaises(ValueError):
            calibration_clock_errors([fit], 1.)

    def test_unknown_split_scales_radius_in_both_directions(self):
        d = dict(tables_K=[[dict(x=[1, 2, 4])]]*2, observations_K=dict(x=2), allowance_K=0)
        # weights 1/4, 1/2, 1/4 give prediction 9/4 and radius 1/4
        solution = [F(1, 2), F(1, 4), 0]*2+[0]

        def allowed(width, observation):
            errors = [dict(x=[0, width, 0])]*2
            rows = constraints(dict(d, observations_K=dict(x=observation)), 0, ["solid"], 0,
                               0, column_errors=errors)
            return all(sum(a*b for a, b in zip(v, solution, strict=True)) <= rhs for v, rhs in rows)

        for y in (2, 2.5):
            self.assertTrue(allowed(.5, y))
            self.assertFalse(allowed(.499, y))
        with self.assertRaises(ValueError):
            allowed(-.1, 2)
