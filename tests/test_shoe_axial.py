import unittest

from benchmarks.shoe_axial import integrate, profile, onset
from benchmarks.shoe_free_bath import rise_bounds


class FullContact(unittest.TestCase):
    def test_onset(self):
        for n in (2, 8, 64):
            self.assertAlmostEqual(profile(n, onset(12)["onset_s"][0], 12).mean(), 5., places=11)

    def test_no_thermal_feedback(self):
        exact = rise_bounds(6., 12)[0]
        def error(n):
            row = integrate(n, pressure_heat=False, reversible=False)["rows"][-1]
            self.assertEqual(row["reversible_inward_J"], 0.)
            return abs(row["mean_K"]-300-exact)
        self.assertLess(error(64), .27*error(32))

    def test_balance_and_time(self):
        a, b = (integrate(16, method=m) for m in ("BDF", "Radau"))
        for left, right in zip(a["rows"], b["rows"]):
            self.assertAlmostEqual(left["force_N"], right["force_N"], delta=1e-4)
            self.assertLess(abs(left["residual_J"]), 1e-10)
            self.assertLess(abs(left["work_error_J"]), 1e-9)
            self.assertTrue(left["mean_K"] < left["face_K"] < 320.)
            self.assertAlmostEqual(left["flux_W_m2"],
                                   (4000+100*left["force_N"])*(320-left["face_K"]), places=6)

    def test_history(self):
        for times in ([2.], [4., 4.], []):
            with self.assertRaises(ValueError):
                integrate(times=times)
