import unittest

from benchmarks.shoe_face_checks import compare, request, summary


class MeshChecks(unittest.TestCase):
    def test_localized_contact(self):
        data = request(halvings=1, background=4000.)
        self.assertEqual(data["model"]["initial_K"], [300.]*27)
        data["first_trials_K"] = data["first_trials_K"][:2]
        result = compare(**data)
        self.assertTrue(result["complete"])
        a, b, c, d = summary(result)
        self.assertLess(a["end_force_N"], 1e-4)
        self.assertAlmostEqual(a["end_force_N"], b["end_force_N"])
        self.assertGreater(c["end_force_N"], 3.)
        self.assertAlmostEqual(c["end_force_N"], d["end_force_N"])
        self.assertTrue(0 < a["end_area_m2"] < c["end_area_m2"] < 1e-4)
        self.assertLessEqual(max(c["first_pass"].values()), c["iterations"][0])

    def test_no_field_on_failure(self):
        row, = summary(dict(levels=[dict(times_s=[0., 1.], trials=[
            dict(unresolved="failed", failed_iteration=dict(interval=0, failed_checks=[["trace_Pa"]]))])]))
        self.assertEqual(row["failed_checks"], ["trace_Pa"])
        self.assertNotIn("end_area_m2", row)
