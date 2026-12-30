from copy import deepcopy
import unittest

from benchmarks.shoe_separatrix import screen
from os_physics.project import run


class Tolerance(unittest.TestCase):
    def test_grid(self):
        data = screen()
        data["initial_Pa"] = data["initial_Pa"][:2]
        data["tolerances_Pa"] = [.01, .1]
        original = deepcopy(data)
        report = run(data, "stop_starts")
        self.assertEqual(data, original)
        self.assertTrue(report["complete"])
        self.assertEqual(len(report["pairs"]), 6)
        first, second = report["pairs"][:2]
        self.assertTrue(first["same_seed"])
        self.assertFalse(first["same_tolerance"])
        self.assertFalse(second["same_seed"])
        self.assertTrue(second["same_tolerance"])
        for row in report["trials"]:
            self.assertLessEqual(row["final_mismatch_Pa"][0], row["tolerance_Pa"])

    def test_partial(self):
        data = screen()
        data["initial_Pa"] = [0.]
        data["model"]["stop_feedback"]["max_iterations"] = 1
        data["tolerances_Pa"] = [1., 2e7]
        result = run(data, "stop_starts")
        self.assertFalse(result["complete"])
        self.assertIn("unresolved", result["trials"][0])
        self.assertEqual(result["solved"], 1)
        self.assertEqual(result["pairs"], [])

    def test_invalid(self):
        data = screen()
        for tolerances in ([1.], [True, 2.], [0., 1.], [1., 1.]):
            with self.assertRaisesRegex(ValueError, "tolerances_Pa"):
                run(dict(data, tolerances_Pa=tolerances), "stop_starts")
        with self.assertRaisesRegex(ValueError, "fixed time"):
            run(dict(data, restart={}), "stop_starts")

    def test_signed_window_difference(self):
        from benchmarks.shoe_readout import case
        from mpmath import mp
        data = case()
        # Avoid depending on which side of 3e-8 the current stack falls.
        data["tolerances_Pa"] = [.01, 1.e-8]
        out = run(data, "stop_starts")
        self.assertTrue(out["complete"])
        first, last = out["trials"]
        left, right = [r["readouts"]["stop"]["windows"] for r in (first, last)]
        delta = out["pairs"][0]["window_difference_K"]["stop"]
        slope = last["mean_temperature_K"][0]-first["mean_temperature_K"][0]
        ctx = mp.clone()
        ctx.dps = 60
        tau = ctx.mpf(.2)
        def integral(t):
            t = ctx.mpf(t)
            return slope*(t*t/2-tau*t-tau*tau*ctx.expm1(-t/tau))
        for a, b, diff in zip(left, right, delta):
            lo, hi = a["start_s"], a["end_s"]
            exact = float((integral(hi)-integral(lo))/(hi-lo))
            self.assertAlmostEqual(diff, exact, delta=max(1.e-25, abs(exact)*1.e-12))
            self.assertAlmostEqual(diff, b["mean_K"]-a["mean_K"], delta=2.e-12)
