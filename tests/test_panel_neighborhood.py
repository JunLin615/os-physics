from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import joint, neighborhood
from test_panel_joint_readout import case


class Neighborhood(unittest.TestCase):
    def test_exact_boundary_and_capped_jump(self):
        # Gain at most 5/4, jump at most 1/2 even with a looser cap.
        gap = F(2000, 41)*(F(5, 4)*3+F(1, 2))+F(5, 2)
        r = neighborhood(gap, .25, 1., 1, 1, 1, 1, 1)
        self.assertEqual(r["remaining_K"], [0., 0.])
        self.assertFalse(r["conditionally_separated"])

    @patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
    def test_allow_disturbance_without_double_counting(self, _):
        cal, records = case()
        radii = [0., 0., .001, 0., .00002]
        out = joint(cal, records, .0001, neighborhood_radii=radii)["neighborhood"]
        self.assertTrue(out["conditionally_separated"])
        self.assertAlmostEqual(out["remaining_K"][0], .00006)
        for args in (dict(step_K=1.e-6), dict(reserve=1.e-6), dict(sample_s=1.e-7)):
            with self.assertRaises(ValueError):
                joint(cal, records, .0001, neighborhood_radii=radii, **args)
