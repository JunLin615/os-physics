from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_calibration_grid import study
from benchmarks.panel_shared_spill import shared_margin
from test_panel_calibration_grid import inputs


class RetainedSets(unittest.TestCase):
    def test_drop_without_reallocating_bins(self):
        # At times 1,2,3 the worst pair requires radius 3,1,-1 respectively.
        split = [([0], rhs) for rhs in (-6, -2, 2)]*12
        args = ([([0], 0)], split, [1, 2, 3], [[1, 2, 3]]*2, [[0]*3]*2,
                1, [(0, 3, 1)], F(1, 20), 3)
        for omit, expected, active in [([3], 3, 1), ([1], 1, 2), ([1, 2], -1, 3)]:
            fit = shared_margin(*args, omit, retained_only=True)
            self.assertEqual(fit["root_model_K"], [expected]*2)
            self.assertEqual(fit["bins_per_model"], [3, 3])
            self.assertEqual(fit["support_s"], [active])
            self.assertEqual(fit["conditionally_separated"], expected > 0)
            self.assertEqual([F(w) for _, w in fit["dual"]], [F(1, 2)])
        with self.assertRaises(ValueError):
            shared_margin(*args, [1, 2, 3], retained_only=True)
        with patch("benchmarks.panel_shared_spill.optimize", return_value=None):
            fit = shared_margin(*args, [1], retained_only=True)
            self.assertIn("unresolved", fit)
            self.assertNotIn("conditionally_separated", fit)

    @patch("benchmarks.panel_calibration_grid.calibrate", return_value={"tables_K": []})
    @patch("benchmarks.panel_calibration_grid.joint", return_value={})
    def test_same_original_holdouts(self, joint, _):
        data = inputs()
        data[0]["pulse"] = dict(times_s=[.003, .01, .02, .055, .06, .1])
        study(data, exclusions=iter([.055, .01]))
        self.assertEqual(joint.call_count, 4)
        for call in joint.call_args_list:
            self.assertEqual(call.kwargs["retained_sets"],
                             [[.003, .01, .055, .1], [.003, .055, .1],
                              [.003, .01, .1], [.003, .1]])
            self.assertEqual(call.kwargs["observations_K"], {.02: .391, .06: .453})
        with self.assertRaises(ValueError):
            study(data, exclusions=[.02])
