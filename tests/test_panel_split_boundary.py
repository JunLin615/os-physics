from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import joint
from test_panel_joint_readout import case


class SplitBoundary(unittest.TestCase):
    @patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 1., 0.]})
    def test_recover_minimum_outer_split_independently_of_trial(self, rebuild):
        cal, records = case()
        cal["observations_K"]["a"] = .5
        cal["allowance_K"] = records[0]["allowance_K"] = 0.
        cal["tables_K"] = [[rebuild.return_value]*2]*2
        p = records[0]["pulse"]
        # Each bead fraction plus its offset equals .5 within e.
        # Each pulse has a single visible step whose error is e.
        e = 2.**-15
        p["endpoints"][1][0]["step_K"][0] = 16*e
        p["allowance_K"] = 2*e
        # Required split radius = 8e - 2e (readout) - e (calibration)
        #                            - e (pulse step).
        for radius in (0., 3*e, 4*e, 5*e):
            r = joint(cal, records, .0005, fraction_allowance=radius, causal=True,
                      neighborhood_radii=[0.]*4+[e], calibration_step_K=e)
            local = r["neighborhood"]["causal"]
            split = local["split_boundary"]
            self.assertEqual(F(split["exact_radius"]), F(4*e))
            self.assertEqual(split["minimum_outer_radius"], [4*e]*2)
            self.assertEqual(split["below_boundary"], radius < 4*e)
            self.assertEqual(local["conditionally_separated"], radius < 4*e)
