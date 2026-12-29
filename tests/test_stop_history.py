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

    def test_event_changes(self):
        for gap, status in [(5.15, "paired"), (5.12, "different_sequence"), (5.11, "none_detected")]:
            case, node = coupon(gap_m=gap*1e-6)
            r = compare(case, [0., 1e6], self.settings, 1, node)
            events = r["changes"][0]["events"]
            self.assertEqual(events["status"], status)
            if status == "paired":
                self.assertAlmostEqual(events["shifts_s"][0], -.125555, places=5)
            else:
                self.assertNotIn("shifts_s", events)
        with self.assertRaises(ValueError):
            compare(case, [0., 1e6], self.settings, 1, 0)

    def test_watch_rejects_opposite_signs_under_loose_tolerances(self):
        case = model(1, 0.)
        node = case["structure"]["stops"][0]["faces"][0][0]
        r = compare(case, [0., 15e6], dict(depth=0, spread_K=100., spread_N=1e9), 1, node)
        self.assertEqual(r["levels"][0]["attempts"][0]["reason"], "contact_disagreement")
        self.assertEqual(r["changes"][0]["events"]["status"], "incomplete")

    def test_limits_stop_or_exhaust(self):
        case, node = coupon()
        r = compare(case, [0., 1e6], self.settings, 3, node,
                    dict(temperature_K=.5, pressure_Pa=1e6, event_s=.1))
        self.assertTrue(r["within_changes"])
        self.assertEqual(len(r["levels"]), 3)
        self.assertCountEqual(r["changes"][0]["unmet"], ["temperature_K", "event_s"])
        r = compare(model(2, 0.), [0., 15e6], self.settings, 1, limits=dict(heat_J=0.))
        self.assertFalse(r["within_changes"])
        self.assertEqual(r["changes"][0]["unmet"], ["partial_refinement"])
        with self.assertRaises(ValueError):
            compare(case, [0., 1e6], self.settings, 2, limits=dict(event_s=.2))

    def test_no_event_is_not_zero_error(self):
        case, node = coupon(gap_m=5.11e-6)
        r = compare(case, [0., 1e6], self.settings, 1, node, dict(event_s=1.))
        self.assertFalse(r["within_changes"])
        self.assertEqual(r["changes"][0]["unmet"], ["no_paired_event"])

    def test_unresolved_sign_before_detecting_reversal(self):
        case, node = coupon(gap_m=5.04e-6)
        case["times_s"] = [0., .5, 1.]
        case["stop_feedback"]["bath_K"] = [290., 320.]
        data = compare(case, [0., 1e6], self.settings, 1, node, dict(sign_factor=1.))
        self.assertFalse(data["within_changes"])
        d = data["changes"][0]
        self.assertEqual(d["unmet"], ["sign_factor"])
        self.assertEqual(d["events"]["status"], "none_detected")
        self.assertAlmostEqual(d["minimum_margin"]["time_s"], .5)
        self.assertLess(d["minimum_margin"]["margin_Pa"], -20000.)
        self.assertGreater(d["minimum_margin"]["fine_Pa"], 0.)
