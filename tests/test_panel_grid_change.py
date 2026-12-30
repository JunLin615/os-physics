from copy import deepcopy
import unittest

from benchmarks.panel_grid_change import change


class GridChange(unittest.TestCase):
    def test_same_gains_used_at_reference(self):
        row = dict(lag_s=.1, off_s=3., step_K=[0, 0], delayed_K=[[0, 0], [0, 0]])
        pulse = dict(times_s=[1, 2], models=["first"], jump_s=[[1]], off_s=3.,
                     jitter_s=0., lag_drift_s=0., relative=.5, cap=.25, allowance_K=.01,
                     endpoints=[[row]])
        a = dict(observations_K={}, timestamp_s=3., allowance_K=.01, clock_s=0., pulse=pulse,
                 fits=[dict(lag_s=.1, wire_J_K=.002, depth_contrast=.5)])
        b = deepcopy(a)
        y = b["pulse"]["endpoints"][0][0]
        y.update(step_K=[1, 1], delayed_K=[[0, 1], [0, 0]])
        # Equal raw intervals, but the difference of readings is limited
        # by the gain jump rather than the full gain span.
        x, z = change(a, b, 1)["results"][0]["samples"]
        self.assertEqual(x["change_K"], [.5, 1.5])
        self.assertEqual(z["change_K"], x["change_K"])
        self.assertEqual(z["contrast_change_K"], [-.25, .25])
        self.assertIn("unresolved", change(a, dict(skipped="calibration"), 1))
        y["lag_s"] = .2
        with self.assertRaises(ValueError):
            change(a, b, 1)
        row["lag_s"] = .2
        with self.assertRaises(ValueError):
            change(a, b, 1)
