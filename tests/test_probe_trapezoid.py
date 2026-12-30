import unittest

from benchmarks.probe_trapezoid import request
from os_physics.probe_step import fit_windows, solve


class Pulse(unittest.TestCase):
    def test_switched_ode(self):
        for rise in (0., .002, .0155):
            case = request(rise_s=rise)
            self.assertTrue(solve(case)["feasible_witness"])
            record = case["record"]
            result = fit_windows(record, .003, .001, .75, rise, [.4, .1], .0155)
            for obs, (a, b) in zip(record["samples_K"], result["responses"]):
                self.assertAlmostEqual(obs-300, a, delta=2e-9)
                self.assertLess(b-a, 1e-12)

    def test_late_cutoff(self):
        case = request(.016)
        result = fit_windows(case["record"], .003, .001, .75, .002, [.4, .1], .016)
        self.assertIn("witness", result["first_five"])
        self.assertTrue(result["full"]["excluded"])
        self.assertTrue(solve(case)["excluded"])
        case["options"]["pulse_s"] = .001
        with self.assertRaises(ValueError):
            solve(case)
