import unittest

from benchmarks.panel_followup import inputs
from benchmarks.panel_switch_refine import refine


class Refine(unittest.TestCase):
    def test_identical_and_budget(self):
        fits = [dict(ny=6, nz=4, depth_contrast=.5, wire_J_K=.002, lag_s=.003,
                     joint=dict(feasible=True, bias_K=[0., 0.]))]*2
        data, excluded, failed = inputs(fits, [.005, .02, .1], [.004, .005, .05])
        record = dict(calibration=dict(fits=fits), step_table=data, gain_changes=2,
                      excluded=excluded, unresolved=failed)
        direct = refine(record, .01, 0, 4)
        self.assertEqual(direct["remaining"][0]["limit"], "depth")
        fine = refine(record, .01, 3, 4)
        self.assertEqual(fine["children_attempted"], 4)
        self.assertEqual(len(fine["remaining"]), 4)
        self.assertTrue(all(row["limit"] == "budget" for row in fine["remaining"]))
        self.assertEqual(fine["separated_leaves"], 0)
        self.assertEqual(fine["evaluated_columns"], 8)
        data["models"]["model_0"]["step_K"][0] += .01
        with self.assertRaisesRegex(ValueError, "regenerate"):
            refine(record, .01, 2, 4)
