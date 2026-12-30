import unittest

from benchmarks.shoe_failure_trace import case
from os_physics.stop_starts import compare


class FailedIteration(unittest.TestCase):
    def test_native_traces(self):
        request = case()
        request["model"]["stop_feedback"]["max_iterations"] = 4
        result = compare(**request)
        warm, unresolved = result["trials"]
        self.assertEqual(warm["accepted_iterations"][0]["trace_Pa"], warm["first_mismatch_Pa"])
        failure = unresolved["failed_iteration"]
        self.assertEqual(failure["interval"], 0)
        self.assertEqual(len(failure["trace_Pa"]), 4)
        self.assertEqual(failure["trace_Pa"][0], warm["first_mismatch_Pa"][0])
        self.assertIn("unresolved", unresolved)
        self.assertNotIn("accepted_iterations", unresolved)
        self.assertFalse(result["complete"])
        request.pop("iteration_traces")
        warm.pop("accepted_iterations")
        unresolved.pop("failed_iteration")
        self.assertEqual(result, compare(**request))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            compare(**case(), restart={})

    def test_power_residuals_are_preserved(self):
        request = case()
        request["model"]["stop_feedback"].update(max_iterations=2,
            reversible_tolerance_W=1e-18, contact_tolerance_W=1e-18)
        trial = compare(**request)["trials"][0]
        for key in ("trace_Pa", "heat_trace_W", "contact_trace_W"):
            self.assertEqual(len(trial["failed_iteration"][key]), 2)

    def test_failed_later_step_keeps_only_prior_diagnostics(self):
        request = case()
        model = request["model"]
        model["times_s"].append(2*model["times_s"][1])
        model["stop_feedback"]["max_iterations"] = 1
        result = compare(**request)
        later, early = result["trials"]
        self.assertEqual(later["failed_iteration"]["interval"], 1)
        self.assertEqual(early["failed_iteration"]["interval"], 0)
        self.assertNotIn("prior_iterations", early)
        self.assertNotIn("accepted_iterations", later)
        self.assertFalse(result["complete"])
        self.assertLess(later["prior_iterations"][0]["trace_Pa"][0], .01)
        self.assertGreater(later["failed_iteration"]["trace_Pa"][0], 1e6)
        model["stop_feedback"]["max_iterations"] = 30
        solved = compare(**request)["trials"][0]
        self.assertEqual(later["prior_iterations"], solved["accepted_iterations"][:1])
        model["stop_feedback"]["max_iterations"] = 1
        request.pop("iteration_traces")
        self.assertNotIn("prior_iterations", compare(**request)["trials"][0])

    def test_all_limits_per_iteration(self):
        request = case()
        request["model"]["stop_feedback"].update(max_iterations=2,
            reversible_tolerance_W=1e-18, contact_tolerance_W=1e-18)
        for trial in compare(**request)["trials"]:
            history = trial["failed_iteration"]
            self.assertEqual(history["limits"]["trace_Pa"], trial["tolerance_Pa"])
            self.assertEqual(len(history["limits"]), 3)
            for i, failures in enumerate(history["failed_checks"]):
                self.assertTrue(failures)
                for key, limit in history["limits"].items():
                    self.assertEqual(key in failures, history[key][i] > limit)

    def test_equality_and_nonfinite(self):
        from os_physics.stop_starts import _history
        row = _history(0, dict(trace_Pa=[float("nan"), .01]), {})
        self.assertEqual(row["failed_checks"], [["trace_Pa"], []])
        self.assertIsNone(row["trace_Pa"][0])
