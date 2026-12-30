import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.shoe_recouple import compare, event_history, iterate
from benchmarks.shoe_unload import equivalent


class EventHeat(unittest.TestCase):
    def test_reversal(self):
        t = np.arange(4.)
        d = [0., 1e-6, 1e-6, 4e-6]
        p = np.array([5e6, 5e6, -5e6, 5e6])
        row = event_history(p[:, None], np.array([1e-4]), d, t, 1e8,
                            lambda q: np.array([.25, .75])*q[0], 8)
        ref = equivalent(p, 1e-4, d, t, 1e8)
        for a, b in zip(row["steps"], ref["steps"]):
            self.assertAlmostEqual(a["position_m"], b["position_m"], delta=1e-18)
            self.assertAlmostEqual(sum(a["nodal_J"]), b["dissipated_J"], delta=1e-18)

    def test_event_budget(self):
        p = np.array([[1.], [-1.]])
        failed = event_history(p, np.ones(1), [0., 1.], [0., 1.], 1., lambda v: v, 1)
        self.assertIn("unresolved", failed)
        with patch("benchmarks.shoe_recouple.correct", return_value=dict(steps=[])):
            run = iterate([], [], dict(steps=[dict(nodal_J=[0.])]), lambda _: failed,
                          {}, 1, 1., 0., 1.e-10, 1)
        self.assertEqual(run["status"], "unresolved")
        self.assertEqual(run["iterations"][0]["loss"], failed)
        with self.assertRaises(ValueError):
            compare(event_limit=1)

    def test_thermal(self):
        run, = compare(1, n=1, level=2, seeds=[0.], drive_N_m=1e7, event_limit=100)["runs"]
        self.assertEqual(run["status"], "within_source_tolerance")
        row = run["iterations"][-1]
        self.assertGreater(row["deposited_J"], 0.)
        self.assertAlmostEqual(row["deposited_J"], row["loss"]["dissipated_J"], delta=1e-14)
        self.assertLess(row["loss"]["max_abs_residual_J"], 1e-18)
