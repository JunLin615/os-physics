import json
from pathlib import Path
import unittest

from benchmarks.axial_windows import study
from os_physics import solve


class SensorBounds(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]/"examples"/"axial_windows.json").read_text())

    def test_ideal_reconstruction(self):
        data = study()
        result = solve(dict(self.case, probes=data["probes"], clock_error_s=0., lag_max_s=0.))
        for actual, expected in zip(result["temperature_K"], data["request"]["temperature_K"]):
            self.assertEqual(actual, [max(expected[0], 300.), expected[1]])
        self.assertEqual(result["free_travel_m"][1], data["bounds"]["free_travel_m"][1])

    def test_lag_and_guard(self):
        base = solve(self.case)
        slow = solve(dict(self.case, lag_max_s=.04))
        uncertain = solve(dict(self.case, clock_error_s=.055))
        self.assertEqual(base["clearance_comparison"], "below")
        self.assertEqual(slow["clearance_comparison"], "unresolved")
        self.assertAlmostEqual(uncertain["free_travel_m"][1], slow["free_travel_m"][1])

    def test_exact_lag_response_to_step(self):
        import math
        for probe in self.case["probes"]:
            before, after = probe["windows"]
            before["indicated_C"] = 26.85
            after["indicated_C"] = 26.85+6*(1-math.exp(-5))
        result = solve(dict(self.case, clock_error_s=0., terminal_error_K=0., error_K=0.))
        self.assertAlmostEqual(result["mean_K"][1], 306.)

    def test_inconsistent_and_invalid(self):
        for opts in (dict(probes=[{}]), dict(error_K=-1), dict(clock_error_s=.101),
                     dict(lag_max_s=-1), dict(initial_K=0.)):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **opts))
        self.case["probes"][0]["windows"][1]["indicated_C"] = 24.
        result = solve(self.case)
        self.assertFalse(result["compatible"])
        self.assertEqual(result["conflict_index"], 0)

    def test_weighted_response(self):
        import math
        from scipy.integrate import quad
        from os_physics.axial_windows import _response
        for z in (1e-10, .01, .249, .25, 1., 24., 100.):
            for a, b in ((0., 1.), (1., 0.), (1., 3.)):
                ref = quad(lambda u: -math.expm1(-z*u)*2*(a+(b-a)*u)/(a+b), 0., 1.)[0]
                self.assertAlmostEqual(_response(0., z, 1., [a, b]), ref, delta=1e-13*ref)

    def test_known_aperture(self):
        self.case["lag_max_s"] = .04
        before = solve(self.case)
        for probe in self.case["probes"]:
            probe["late_weights"] = [0., 1., 0.]
        after = solve(self.case)
        self.assertGreater(after["minimum_response"][0], before["minimum_response"][0])
        self.assertEqual(after["clearance_comparison"], "unresolved")
        self.assertLess(after["free_travel_m"][1], 2.007e-6)
        for probe in self.case["probes"]:
            probe["late_weights"] = [0., 1.]
        self.assertEqual(solve(self.case)["clearance_comparison"], "below")
        self.case["probes"][0]["late_weights"] = [0, 0]
        with self.assertRaises(ValueError):
            solve(self.case)
