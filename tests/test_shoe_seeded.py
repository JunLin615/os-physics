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
