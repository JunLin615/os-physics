import unittest

from benchmarks.shoe_seeded import request
from os_physics import solve


class Seeded(unittest.TestCase):
    def test_two_branches(self):
        for start, end in [(314.1136748392244, 315.0704506083),
                           (314.1384313124082, 315.0949157048)]:
            data = request(1.5205458326405619, start)
            result = solve(data)
            self.assertEqual(result["history_K"][0], [300.]*8)
            self.assertAlmostEqual(result["history_K"][1][1], start, delta=1e-7)
            self.assertAlmostEqual(result["history_K"][2][1], end, delta=1e-7)
            a, b = result["intervals"]
            self.assertAlmostEqual(a["stored_J"], start-300., delta=1e-7)
            self.assertIn("first_trial_K", a["stop_feedback"])
            self.assertNotIn("first_trial_K", b["stop_feedback"])
            self.assertLess(max(abs(r["imbalance_J"]) for r in (a,b)), 1e-9)

    def test_guess_is_not_imposed(self):
        result = solve(request(1., 301.))
        self.assertEqual(result["history_K"][1], [300.]*8)

    def test_invalid(self):
        for extra in [dict(initial_Pa=1.), dict(first_trial_K=[300.]), dict(first_trial_K=[0.]*8)]:
            data = request(1., 300.)
            data["stop_feedback"].update(extra)
            with self.assertRaisesRegex(ValueError, "first_trial_K"):
                solve(data)

    def test_scalar_study(self):
        from os_physics.stop_starts import compare
        with self.assertRaisesRegex(ValueError, "first_trial_K"):
            compare(request(1., 300.), [0., 1.])

    def test_fixed_grid_fields(self):
        from os_physics.stop_starts import compare
        from copy import deepcopy
        data = request(1.5205458326405619, 314.1136748392244)
        warm = data["stop_feedback"].pop("first_trial_K")
        original = deepcopy(data)
        result = compare(data, first_trials_K=[[300.]*8, warm], iteration_traces=True)
        self.assertEqual(result["solved"], 2)
        self.assertGreater(result["pairs"][0]["peak_difference_K"], 14.)
        self.assertIn("accepted_iterations", result["trials"][1])
        self.assertEqual(data, original)
        out = compare(data, first_trials_K=[warm], tolerances_Pa=[.1, 1.])
        self.assertTrue(out["complete"])
        self.assertTrue(out["pairs"][0]["same_seed"])

    def test_invalid_field_starts(self):
        from os_physics.stop_starts import compare
        data = request(1., 301.)
        warm = data["stop_feedback"].pop("first_trial_K")
        for fields in ([warm], [warm, warm], [warm, [1.]], [warm, [-1.]*8]):
            with self.assertRaises(ValueError):
                compare(data, first_trials_K=fields)
        with self.assertRaises(ValueError):
            compare(data, [0., 1.], first_trials_K=[warm, [300.]*8])

    def test_replay_whole_grids(self):
        from os_physics.stop_starts import compare
        data = request(1.5205458326405619, 314.1136748392244)
        warm = data["stop_feedback"].pop("first_trial_K")
        data["stop_feedback"]["bath_K"] = [320., 290.]
        out = compare(data, first_trials_K=[[300.]*8, warm], halvings=1)
        self.assertTrue(out["complete"])
        self.assertEqual(out["levels"][1]["times_s"][::2], data["times_s"])
        change = out["changes"][0]["differences"][1]
        self.assertLess(change["signed_K"], -14.)
        self.assertAlmostEqual(change["net_heat_change_J"], sum(change["interval_heat_change_J"]))
        self.assertEqual(data["stop_feedback"]["bath_K"], [320., 290.])

    def test_bisection_preserves_loads(self):
        from os_physics.stop_starts import _bisect_fields
        data = dict(times_s=[0., 1., 3.], fixed_K={"2": [300., 302., 298.]},
                    additional_sources={"a": dict(power_scale=[1., 3.])},
                    snapshot_indices=[0, 2], stop_feedback=dict(bath_K=[310., 315.]))
        _bisect_fields(data)
        self.assertEqual(data["times_s"], [0., .5, 1., 2., 3.])
        self.assertEqual(data["fixed_K"]["2"], [300., 301., 302., 300., 298.])
        self.assertEqual(data["snapshot_indices"], [0, 4])
        self.assertEqual(data["additional_sources"]["a"]["power_scale"], [1., 1., 3., 3.])
        self.assertEqual(data["stop_feedback"]["bath_K"], [310., 310., 315., 315.])

    def test_failed_guess_kept_on_each_grid(self):
        from os_physics.stop_starts import compare
        data = request(1., 315.)
        warm = data["stop_feedback"].pop("first_trial_K")
        data["stop_feedback"]["max_iterations"] = 1
        out = compare(data, first_trials_K=[[300.]*8, warm], halvings=1)
        self.assertFalse(out["complete"])
        for level in out["levels"]:
            self.assertIn("unresolved", level["trials"][1])
        self.assertFalse(out["changes"][0]["complete"])
        self.assertNotIn(1, [r["trial"] for r in out["changes"][0]["differences"]])

    def test_field_grid_checks(self):
        from os_physics.stop_starts import compare
        data = request(1., 301.)
        warm = data["stop_feedback"].pop("first_trial_K")
        out = compare(data, first_trials_K=[[300.]*8, warm], halvings=1, iteration_traces=True)
        self.assertTrue(out["complete"])
        for level in out["levels"]:
            for trial in level["trials"]:
                self.assertEqual(len(trial["accepted_iterations"]), len(level["times_s"])-1)
                for history in trial["accepted_iterations"]:
                    self.assertEqual(history["failed_checks"][-1], [])
                    self.assertTrue(all(history["failed_checks"][:-1]))
