import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import joint
from test_panel_joint_readout import case


@patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
class CalibrationUncertainty(unittest.TestCase):
    def test_expansion_changes_only_secondary_gap(self, _):
        cal, records = case()
        cal["allowance_K"] = records[0]["allowance_K"] = .0001
        for error in (.00004, .00015):
            result = joint(cal, records, None, neighborhood_radii=[0.]*5,
                           calibration_step_K=error)
            self.assertAlmostEqual(result["pulse_deficit_K"][0], .0001)
            bound = result["neighborhood"]
            # Each hypothesis may shift its bias by an extra error
            # in the helpful direction. Half the spread falls by error.
            self.assertAlmostEqual(bound["remaining_K"][0], .0001-error)
            self.assertEqual(bound["conditionally_separated"], error < .0001)
            self.assertEqual(cal["allowance_K"], .0001)

    def test_fixed_offset_limit_survives(self, _):
        cal, records = case()
        bound = joint(cal, records, .0001, neighborhood_radii=[0.]*5,
                      calibration_step_K=.0002)["neighborhood"]
        self.assertAlmostEqual(bound["expanded_deficit_K"][0], .0001)
        with self.assertRaises(ValueError):
            joint(cal, records, None, calibration_step_K=.0002)
