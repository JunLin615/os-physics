import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class PassiveContact(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/sliding_passive.json").read_text())

    def test_two_events(self):
        result = solve(self.case)
        fb = result["thermal_feedback"]
        self.assertEqual(fb["status"], "converged")
        rows = fb["replay"]["history"]
        self.assertTrue(0 < rows[1]["contact_fraction"][0] < 1)
        self.assertTrue(0 < rows[2]["contact_fraction"][1] < 1)
        self.assertEqual(rows[0]["external_normal_work_J"], [0, 0])
        # Unloading to zero at exactly 300.5 K, independently integrate T G dN.
        total = sum(step["reversible_heat_J"][0] for step in rows)
        self.assertAlmostEqual(total, 300.25*2e-6, places=13)
        ledger = fb["replay"]["energy"]
        self.assertLess(ledger["peak_abs_imbalance_J"], 1e-12)
        self.assertLess(abs(ledger["total"]["conversion_error_J"]), 1e-14)
        self.assertGreater(ledger["total"]["sink_J"], 0)
        self.assertGreater(ledger["total"]["environment_J"], 0)
        self.assertGreater(ledger["total"]["dissipation_J"], 0)

    def test_adiabatic_compression(self):
        # One pad, no slip. Solve C dT = G (T0 + dT/2) k (du + G dT)
        # directly for the small root at prescribed displacement du.
        from scipy.optimize import brentq
        case = json.loads((Path(__file__).parents[1]/"examples/sliding_feedback.json").read_text())
        del case["feedback_tolerance_m"]
        case["network"]["power_W"][0] = 0
        case.update(passive_tolerance_K=1e-12, thermal_closure_m_K=[[1e-6, 0, 0]],
                    a_m=[[.001],[.001]], closure_m=[[1e-6],[2e-6]])
        fb = solve(case)["thermal_feedback"]
        self.assertEqual(fb["status"], "converged")
        expected = brentq(lambda d: .01*d - (300+d/2)*1e-6*(1+d), 0, .1)
        result = fb["replay"]
        self.assertAlmostEqual(result["thermal"]["temperature_K"][0], 300+expected, places=11)
        self.assertAlmostEqual(result["energy"]["total"]["work_J"], (1.5+.5*expected)*1e-6)
        self.assertLess(result["energy"]["peak_abs_imbalance_J"], 1e-13)

    def test_nonconvergence_and_limits(self):
        fb = solve(dict(self.case, feedback_iterations=1))["thermal_feedback"]
        self.assertEqual(fb["status"], "iteration_limit")
        self.assertGreater(fb["replay"]["energy"]["peak_abs_imbalance_J"], 1e-10)
        for patch in ({"feedback_tolerance_m": 1e-8}, {"shear_per_closure": [0, .1]},
                      {"passive_tolerance_K": -1}, {"thermal_closure_m_K": [[0]]}):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **patch))
        self.case["thermal_closure_m_K"][0][0] = -1e-5
        with self.assertRaisesRegex(ValueError, "heat capacity"):
            solve(self.case)

    def test_fixed_temperature(self):
        self.case["network"]["fixed_K"] = {str(i): 300 for i in range(5)}
        self.case["closure_m"][-1][0] = -1e-6
        fb = solve(self.case)["thermal_feedback"]
        last = fb["replay"]["history"][-1]
        np.testing.assert_allclose(last["reversible_heat_J"], [6e-4, 0, 0, 0, 0])
        self.assertAlmostEqual(last["external_normal_work_J"][0], -.5e-6)
        self.assertLess(fb["replay"]["energy"]["peak_abs_imbalance_J"], 1e-14)

    def test_extra_power(self):
        network = self.case["network"]
        schedule = [[.002,0,0,0,0],[-.001,0,0,0,0],[0,0,0,0,.003]]
        network["extra_power_W"] = schedule
        for moving in (True, False):
            if not moving:
                del self.case["contact_W_K"]
            result = solve(self.case)
            self.assertEqual(result["thermal_feedback"]["status"], "converged")
            for run in (result, result["thermal_feedback"]["replay"]):
                total = run["energy"]["total"]
                self.assertAlmostEqual(total["external_heat_J"], .0355)
                self.assertLess(abs(total["conversion_error_J"]), 1e-13)
                self.assertLess(abs(total["imbalance_J"]), 1e-12)
            self.assertEqual(network["extra_power_W"], schedule)
        network["extra_power_W"] = schedule[:1]
        with self.assertRaisesRegex(ValueError, "extra_power_W"):
            solve(self.case)

    def test_zero_touch_and_event_order(self):
        self.case.pop("passive_tolerance_K")
        self.case.pop("feedback_iterations")
        self.case.pop("thermal_closure_m_K")
        self.case.update(times_s=[1,2,3,4], closure_m=[[3e-6,-1e-6],[-1e-6,3e-6],
                                                       [0,0],[1e-6,1e-6]])
        events = solve(self.case)["contact_events"]
        self.assertEqual([(e["point"],e["transition"]) for e in events],
                         [(1,"engage"), (0,"release"), (1,"release"), (0,"engage"), (1,"engage")])
        np.testing.assert_allclose([e["time_s"] for e in events], [1.25,1.75,3,3,3])
