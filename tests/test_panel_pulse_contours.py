import unittest
from unittest.mock import patch

from benchmarks.panel_contour_check import pulse_audit, study
from benchmarks.panel_joint_readout import _delayed
from test_panel_joint_readout import case


class PulseContours(unittest.TestCase):
    def setUp(self):
        _delayed.cache_clear()
        self.addCleanup(_delayed.cache_clear)

    @patch("benchmarks.panel_contour_check.kernel")
    @patch("benchmarks.panel_joint_readout.direct_rise")
    def test_archived_terms_and_interior_jump(self, rise, kernel):
        _, records = case()
        records[0]["pulse"]["jump_s"] = [[.005, .01]]*2
        selected = [dict(lag_s=.003, cutoff_s=.05, jump_s=t) for t in (.008, .009)]
        kernel.return_value = lambda f, t: t
        rise.side_effect = lambda f, t: t/2
        out = pulse_audit(records, selected)
        self.assertEqual(out["discrepancy_K"], [.01, .01])
        rows = out["rows"]
        self.assertEqual(len(rows), 12)
        self.assertEqual(rows[0]["original_K"], 0.)
        self.assertAlmostEqual(rows[1]["original_K"], .001)
        self.assertAlmostEqual(rows[7]["alternate_K"], .001)
        self.assertEqual(rows[2]["alternate_K"], 0.)
        kernel.side_effect = ArithmeticError("failed")
        self.assertIn("unresolved", pulse_audit(records, selected))

    @patch("benchmarks.panel_contour_check.pulse_audit")
    @patch("benchmarks.panel_contour_check.audit")
    @patch("benchmarks.panel_contour_check.joint")
    def test_original_step_budget_kept(self, solve, audit, pulse):
        cal, records = case()
        audit.return_value = dict(discrepancy_K=[.001]*2)
        pulse.return_value = dict(discrepancy_K=[1.e-8]*2)
        solve.return_value = dict(selected=[{}, {}])
        r = study(cal, records, [0.], pulse=True)
        self.assertEqual(len(r["fits"]), 3)
        self.assertAlmostEqual(r["fits"][-1]["pulse_step_K"], 1.01e-6)
        self.assertEqual(r["fits"][-1]["calibration_step_K"], .001)
