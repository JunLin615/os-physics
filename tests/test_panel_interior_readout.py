import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import _delayed, joint
from test_panel_joint_readout import case


@patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
class InteriorReadout(unittest.TestCase):
    def setUp(self):
        _delayed.cache_clear()
        self.addCleanup(_delayed.cache_clear)
        self.cal, self.records = case()
        self.records[0]["jitter_s"] = 8.e-6
        self.records[0]["pulse"].update(lag_drift_s=10.e-6, times_s=[.06])

    def test_all_steps_at_new_lag(self, _):
        with patch("benchmarks.panel_joint_readout.direct_rise", return_value=0.) as rise:
            r = joint(self.cal, self.records, None, lag_position=[.5, -.5], off_position=[0., .5])
        self.assertEqual(r["minimum_offset_allowance_K"], [0., 0.])
        for i, (lag, cutoff) in enumerate([(.003+5.e-6, .05), (.003-5.e-6, .05+4.e-6)]):
            calls = rise.call_args_list[3*i:3*i+3]
            self.assertEqual([c.args[0]["lag_s"] for c in calls], [lag]*3)
            self.assertEqual([c.args[1] for c in calls], [.06, .06-.01, .06-cutoff])
            self.assertEqual(r["selected"][i]["cutoff_s"], cutoff)

    def test_clock_and_positions(self, _):
        for positions in ([1., 2.], [0.], [0., float("nan")]):
            with self.assertRaises(ValueError):
                joint(self.cal, self.records, None, lag_position=positions)
        self.records[0]["clock_s"] = 1.e-6
        self.assertIn("unresolved", joint(self.cal, self.records, None, off_position=(.5, 0.)))
