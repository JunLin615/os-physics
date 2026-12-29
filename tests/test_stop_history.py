import unittest

from benchmarks.shoe_branches import model, roots
from benchmarks.shoe_restart import coupon
from os_physics.stop_starts import compare
from os_physics import solve


class History(unittest.TestCase):
    settings = dict(depth=2, spread_K=1e-6, spread_N=1e-4)

    def test_false_agreement(self):
        case = model(2, 0.)
        self.assertEqual(len(roots(.5)), 3)
        cold = compare(case, [0., 2e6], self.settings, 1)
        self.assertEqual(cold["changes"][0]["temperature_K"]["absolute"], 0.)
        self.assertFalse(cold["changes"][0]["same_partition"])
        hot = compare(case, [0., 2e6, 15e6], self.settings, 1)
        self.assertEqual(hot["levels"][0]["attempts"][0]["reason"], "spread")
        self.assertTrue(hot["changes"][0]["same_partition"])

    def test_interval_baths(self):
        case, _ = coupon()
        case.update(times_s=[0., .25, 1.], snapshot_indices=[0, 2])
        case["stop_feedback"]["bath_K"] = [300., 305.]
        data = compare(case, [0., 1e6], self.settings, 1)
        d = data["changes"][0]
        self.assertTrue(d["complete"])
        self.assertEqual(d["common_samples"], 2)
        self.assertGreater(d["temperature_K"]["absolute"], 0.)
        self.assertAlmostEqual(data["levels"][0]["heat_J"],
                               sum(r["stop_feedback"]["heat_J"] for r in solve(case)["intervals"]), 7)
        self.assertEqual(case["stop_feedback"]["bath_K"], [300., 305.])

    def test_unresolved(self):
        case = model(1, 0.)
        case["stop_feedback"]["max_iterations"] = 1
        d = compare(case, [0., 15e6], self.settings, 1)["changes"][0]
        self.assertFalse(d["complete"])
        self.assertNotIn("heat_J", d)
        with self.assertRaises(ValueError):
            compare(case, [0., 1.], self.settings, True)
