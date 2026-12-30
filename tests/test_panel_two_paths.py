from copy import deepcopy
from fractions import Fraction as F
import json
import unittest
from unittest.mock import patch

from benchmarks.panel_joint_readout import joint, _mixed_steps, _mixed_table
from benchmarks.panel_followup import direct_rise
from test_panel_joint_readout import case


class TwoPaths(unittest.TestCase):
    def setUp(self):
        _mixed_steps.cache_clear()
        self.addCleanup(_mixed_steps.cache_clear)

    def test_two_heat_discretizations_and_causality(self):
        for extra in ({}, dict(q2=[2, 4, 4], cells=8)):
            fit = dict(ny=4, nz=4, wire_J_K=.002, lag_s=.003, depth_contrast=.51, **extra)
            steps = _mixed_steps(json.dumps(fit), .003, .001, (.005, .01), .005, .05)
            expected = sum(direct_rise(dict(fit, lag_s=t), .005) for t in (.002, .004))/2
            self.assertAlmostEqual(float(steps["step_K"][0]), expected, places=12)
            self.assertEqual(steps["delayed_K"], [[0, steps["step_K"][0]], [0, 0]])

    def test_refit_uses_mixed_columns_and_discards_old_pulse(self):
        cal, records = case()
        original = deepcopy((cal, records))
        # Path displacement is quadratic in lag. Both thermal hypotheses
        # agree on the pulse, but only one calibration column group moves.
        def table(fit):
            delta = (fit["lag_s"]-.003)**2 if fit["depth_contrast"] == .51 else 0.
            return {"a": [0., 1000*delta, 2000*delta]}

        with patch("benchmarks.panel_joint_readout.rebuild", side_effect=table), \
             patch("benchmarks.panel_joint_readout.kernel", return_value=lambda f, t: t):
            result = joint(cal, records, None, spread_s=.001)
            self.assertEqual(result["minimum_offset_allowance_K"], [0., 0.])
            self.assertEqual(_mixed_table(records[0]["fits"][1], .001)["a"],
                             [0, F(.001), F(.002)])
            # Every channel of the second hypothesis shifts by 1 mK.
            # Its bias must hit -0.5 mK. The common pulse requires the
            # first bias within 0.2 mK, so zero offset difference remains feasible.
            with patch("benchmarks.panel_joint_readout.rebuild",
                       side_effect=lambda f: {"a": [table(f)["a"][1]]*3}):
                forced = joint(cal, records, None, spread_s=.001)
                self.assertEqual(list(map(F, forced["offsets_K"])), [F(-.0005)]*2)
            for spread in (-.001, .004, float("nan")):
                with self.assertRaises(ValueError):
                    joint(cal, records, None, spread_s=spread)
        self.assertEqual((cal, records), original)
