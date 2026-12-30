import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import joint
from benchmarks.panel_many import optimize
from test_panel_joint_readout import case


@patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
class PulseGap(unittest.TestCase):
    def test_bound_on_offset_retained(self, _):
        cal, records = case()
        row = joint(cal, records, .0001)
        self.assertIn("unresolved", row)
        self.assertTrue(row["budget_incompatible"])
        # 600 µK spread minus 200 µK of offset difference. Half the
        # remaining spread exceeds the 100 µK pulse budget by 100 µK.
        self.assertAlmostEqual(row["minimum_pulse_radius_K"][0], .0002)
        self.assertAlmostEqual(row["pulse_deficit_K"][0], .0001)

    def test_no_basis_is_not_a_proof(self, _):
        cal, records = case()
        with patch("benchmarks.panel_joint_readout.optimize", return_value=None):
            row = joint(cal, records, None)
            self.assertNotIn("budget_incompatible", row)
        calls = iter([lambda *_: None, optimize])
        with patch("benchmarks.panel_joint_readout.optimize", side_effect=lambda *a: next(calls)(*a)):
            row = joint(cal, records, None)
            self.assertFalse(row["budget_incompatible"])
            self.assertEqual(row["minimum_pulse_radius_K"], [0., 0.])
            self.assertNotIn("minimum_offset_allowance_K", row)
