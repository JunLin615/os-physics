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
