import unittest

from benchmarks.shoe_branches import model as warm
from benchmarks.stop_flux import model
from os_physics import solve


def result(data):
    fields = solve(data)
    return fields.get("fields", fields)["intervals"][0]["stop_feedback"]


class StopFlux(unittest.TestCase):
    def test_zero_sum(self):
        for clip in (True, False):
            old = result(model(clip, None))
            self.assertNotIn("contact_trace_W", old)
            self.assertEqual(old["conductance_W_K"], 0.)
            new = result(model(clip))
            # Integrate h*(10y-5) times the cold and warm nodal hats
            # (1-y) and y over normalized width: -5/6 and +5/6 W.
            self.assertAlmostEqual(new["contact_trace_W"][0], 5/3)
            self.assertEqual(new["contact_mismatch_W"], 0.)
            self.assertAlmostEqual(new["conductance_W_K"], 1.)
            self.assertAlmostEqual(new["heat_J"], old["heat_J"])
            if clip:
                self.assertAlmostEqual(sum(map(abs, new["nodal_heat_J"])), 5/3)

    def test_failure(self):
        data = model()
        feedback = data["thermal"]["stop_feedback"]
        feedback["max_iterations"] = 1
        with self.assertRaisesRegex(RuntimeError, "contact power mismatch"):
            solve(data)
        for value in (True, -1., 0.):
            feedback["contact_tolerance_W"] = value
            with self.assertRaisesRegex(ValueError, "contact_tolerance_W"):
                solve(data)

        for value in (float("inf"), float("nan")):
            feedback["contact_tolerance_W"] = value
            with self.assertRaisesRegex(ValueError, "JSON"):
                solve(data)

    def test_reversible(self):
        data = warm(1, 15e6)
        data["stop_feedback"]["contact_tolerance_W"] = 1e-9
        row = result(data)
        self.assertLessEqual(row["contact_mismatch_W"], 1e-9)
        self.assertGreater(row["compression_N"], 0.)
        self.assertLessEqual(row["heat_trace_W"][-1], 1e-10)
        self.assertEqual(len(row["trace_Pa"]), len(row["contact_trace_W"]))
        self.assertIn("energy_change", row)
