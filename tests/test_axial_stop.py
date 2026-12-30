import json
from pathlib import Path
import unittest

from benchmarks.shoe_axial_flux import integrate
from benchmarks.shoe_free_bath import study
from os_physics import solve


class AxialStop(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1]/"examples"/"axial_stop.json"
        self.case = json.loads(path.read_text())

    def test_independent_onset_and_final(self):
        reference = study(12)["onset_s"][0]
        force = integrate(512)["force_N"]
        coarse, fine = [solve(dict(self.case, cells=n)) for n in (32, 64)]
        self.assertLess(abs(fine["touch_s"]-reference), .27*abs(coarse["touch_s"]-reference))
        self.assertLess(abs(fine["history"][-1]["compression_N"]-force), .11)
        gap = study(12)["free_gap_m"][0]
        self.assertGreater(abs(fine["history"][1]["gap_m"]-gap), 2e-10)
        refined = solve(dict(self.case, cells=128, times_s=[0., 2.5]))
        self.assertAlmostEqual(refined["history"][1]["gap_m"], gap, delta=2e-10)

    def test_closure(self):
        output = solve(dict(self.case, method="Radau", cells=16))
        self.assertEqual(len(output["centres_m"]), 16)
        self.assertEqual(len(output["edges_m"]), 17)
        for row in output["history"]:
            self.assertLess(abs(row["residual_J"]), 1e-7)
            p = row["pressure_Pa"]
            d = row["displacement_m"][-1]
            self.assertAlmostEqual(d+row["gap_m"], 2e-6+p/5e12, delta=1e-16)
            self.assertAlmostEqual(row["inward_W"], (320-row["face_K"])*(4000+.01*p)*1e-4)
            self.assertEqual(len(row["temperature_K"]), 16)

    def test_cold_and_closed(self):
        for gap in (0., 2e-6):
            result = solve(dict(self.case, gap_m=gap, background_W_m2K=0.))
            self.assertEqual(result["touch_s"], None if gap else 0.)
            self.assertEqual(result["history"][-1]["temperature_K"], [300.]*64)
        instant = solve(dict(self.case, gap_m=0.))
        self.assertEqual(instant["touch_s"], 0.)
        self.assertGreater(instant["history"][1]["pressure_Pa"], 0.)

    def test_early_end(self):
        result = solve(dict(self.case, times_s=[0., 1.]))
        self.assertIsNone(result["touch_s"])
        self.assertGreater(result["history"][-1]["gap_m"], 0.)

    def test_inputs(self):
        for opts in (dict(cells=True), dict(gap_m=-1), dict(times_s=[1]),
                     dict(times_s=[0, 1, 1]), dict(E_Pa=0), dict(source=""), dict(bath_K=299)):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **opts))
        with self.assertRaisesRegex(ArithmeticError, "capacity"):
            solve(dict(self.case, gap_m=0., alpha_per_K=.01))

    def test_series_brackets(self):
        def interval(n):
            return solve(dict(self.case, reference_modes=n, times_s=[0, 1]))["detached"]
        left, right = interval(1)["interval_s"]
        check = interval(3)
        lo, hi = check["interval_s"]
        self.assertLess(left, lo)
        self.assertLess(hi, right)
        self.assertLess(lo, study(12)["onset_s"][0])
        self.assertGreater(hi, study(12)["onset_s"][1])
        self.assertNotIn("computed_minus_reference_s", check)
        result = solve(self.case)
        self.assertGreater(result["detached"]["computed_minus_reference_s"][0], .001)

    def test_early_slow_and_unreachable(self):
        def check(**kwargs):
            return solve(dict(self.case, **kwargs))["detached"]
        self.assertEqual(check(gap_m=0.)["status"], "initial_touch")
        self.assertEqual(check(gap_m=1e-4)["status"], "no_finite_touch")
        self.assertEqual(check(background_W_m2K=0.)["status"], "no_finite_touch")
        early = check(gap_m=8e-8, reference_modes=1)
        self.assertAlmostEqual(early["interval_s"][0], .05)
        # Weak convection approaches the uniform-capacity heating law.
        import math
        a, b = check(background_W_m2K=.001)["interval_s"]
        uniform = -math.log(.75)*2e7
        self.assertAlmostEqual(a/uniform, 1., places=5)
        self.assertAlmostEqual(b/uniform, 1., places=5)
        with self.assertRaises(ValueError):
            check(reference_modes=False)
