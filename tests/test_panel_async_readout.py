import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import _delayed, joint
from test_panel_joint_readout import case


@patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
class AsyncReadout(unittest.TestCase):
    def setUp(self):
        _delayed.cache_clear()
        self.addCleanup(_delayed.cache_clear)

    def test_separate_delays_and_step_reserve(self, _):
        cal, records = case()
        pulse = records[0]["pulse"]
        pulse["jump_s"] = [[.005, .01]]*2
        with patch("benchmarks.panel_joint_readout.direct_rise", return_value=.0001) as rise:
            out = joint(cal, records, None, jumps=(.006, .009), step_K=.00001)
        self.assertEqual([x["jump_s"] for x in out["selected"]], [.006, .009])
        self.assertEqual([args[1] for args, _ in rise.call_args_list],
                         [.01-.006, .01-.009])
        # Gains fixed at unity cancel the delayed term. The uniform reserve
        # still covers the start and cutoff steps, each with error 10 µK.
        self.assertAlmostEqual(out["minimum_offset_allowance_K"][0], .00022)
        self.assertEqual(out["kernel_penalty_K"], [.00002]*2)
        self.assertIn("unresolved", joint(cal, records, None, step_K=.00006))

    def test_bad_cell_and_failed_step(self, _):
        cal, records = case()
        for args in [dict(jumps=(0., .01)), dict(jumps=(.01,)), dict(step_K=-1.)]:
            with self.assertRaises(ValueError):
                joint(cal, records, None, **args)
        records[0]["pulse"]["jump_s"] = [[.005, .01]]*2
        with patch("benchmarks.panel_joint_readout.direct_rise", side_effect=ArithmeticError("step")):
            self.assertEqual(joint(cal, records, None, jumps=(.008, .01))["unresolved"], "step")
