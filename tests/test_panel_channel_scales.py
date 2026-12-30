from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import joint
from test_panel_joint_readout import case


class ChannelScales(unittest.TestCase):
    @patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 1., 0.]})
    def test_unequal_readout_radii_and_boundary(self, rebuild):
        cal, records = case()
        cal["observations_K"]["a"] = .5
        cal["allowance_K"] = records[0]["allowance_K"] = 0.
        cal["tables_K"] = [[rebuild.return_value]*2]*2
        # Exact bead plus offset fixes the difference. A free rejected path
        # lets the solid share remain unchanged.
        radius = F(.0006)/2-F(.0001)
        for channels, scales in [(("bead", "solid"), [2, 1]), (("solid", "bead"), [1, 2])]:
            kwargs = dict(channels=channels, channel_scales=scales)
            out = joint(cal, records, .0005, **kwargs)
            self.assertEqual(out["channel_scales"], scales)
            self.assertAlmostEqual(out["minimum_fraction_allowance"][0], float(radius/2))
            trial = joint(cal, records, .0005, causal=True, fraction_allowance=.00009,
                          neighborhood_radii=[0]*5, **kwargs)
            r = trial["neighborhood"]["causal"]
            self.assertEqual(F(r["split_boundary"]["exact_radius"]), radius/2)
            self.assertTrue(r["conditionally_separated"])
        for scales in ([1], [0, 1], [1, float("inf")]):
            with self.assertRaises(ValueError):
                joint(cal, records, .0005, channels=["bead", "solid"], channel_scales=scales)
