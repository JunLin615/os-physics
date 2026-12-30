from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import joint
from test_panel_joint_readout import case


@patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 1., 0.]})
class FixedSplit(unittest.TestCase):
    def test_radius_controls_bias_through_shared_readings(self, rebuild):
        cal, records = case()
        cal["observations_K"]["a"] = .5
        cal["allowance_K"] = records[0]["allowance_K"] = 0.
        cal["tables_K"] = [[rebuild.return_value]*2]*2
        # Each fitted bead fraction plus its offset equals 1/2.
        # A split radius r therefore caps the offset difference at 2r.
        for radius in (0., .0001, .00021):
            r = joint(cal, records, .0005, fraction_allowance=radius,
                      neighborhood_radii=[0.]*5, calibration_step_K=.00002)
            needed = .0003-radius
            self.assertAlmostEqual(r["minimum_pulse_radius_K"][0], needed)
            self.assertEqual(r["budget_incompatible"], needed > .0001)
            self.assertAlmostEqual(r["neighborhood"]["remaining_K"][0], needed-.00012)
            hit = r["at_minimum_radius"]
            b, c = map(F, hit["offsets_K"])
            self.assertEqual(b-c, 2*F(radius))
            self.assertEqual(F(hit["common_K"][0]), (b+c+F(.0006))/2)
            for split, offset in zip(hit["solid_bead_rejected"], (b, c)):
                self.assertEqual(F(split[1])+offset, F(1, 2))

    def test_missing_offset_and_invalid_resolution(self, _):
        cal, records = case()
        for limit, radius in ((None, 0.), (.001, -.1), (.001, float("nan"))):
            with self.assertRaises(ValueError):
                joint(cal, records, limit, fraction_allowance=radius)
