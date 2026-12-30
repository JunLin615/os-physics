import json
from pathlib import Path
import unittest

from scipy.optimize import brentq

from os_physics import solve


class StopStiffness(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/stop_shift.json").read_text())
        self.case.update(stop_stiffness_relative_errors=[.1], stop_gap_errors_m=[1.e-8],
                         stop_secant_segments=8)

    def test_patch_equilibrium(self):
        for clipped in (False, True):
            if clipped:
                self.case["stops"][0]["clip_P1"] = True
            report = solve(self.case)["stop_shift"]
            self.assertGreater(report["stiffness_allowance_sqrtJ"], 0.)
            for gap in (8.99e-6, 9.e-6, 9.01e-6):
                for k in (9.e10, 1.e11, 1.1e11):
                    scale = 5.e-5*k

                    def balance(u):
                        a = gap/u
                        return 1.e4*u+scale*u*(1.-a)**3*(1.+a)/6-.1

                    u = brentq(balance, gap, 1.e-5, xtol=1.e-18)
                    r = 1.-gap/u
                    for result in (report, report["local"], report["shared"]):
                        patch, = result["equilibrium"]
                        row = result["readings"]["extension"]
                        for (lo, hi), value in ((row["interval_m"], u), (row["secant_m"], u),
                                                (patch["normal_force_N"], -scale*u*r**3/3),
                                                (patch["energy_J"], scale*u**2*r**4/12),
                                                (patch["active_area_m2"], 5.e-5*r**2)):
                            self.assertLess(lo, value)
                            self.assertGreater(hi, value)
        lo, hi = report["shared"]["readings"]["extension"]["secant_m"]
        self.assertLess(hi-lo, 51.e-9)

    def test_independent_stops(self):
        self.case["stops"].append(dict(self.case["stops"][0], faces=[[0, 1, 3]], gap_m=9.4e-6))
        self.case.update(stop_stiffness_relative_errors=[.1, .2], stop_gap_errors_m=None)
        report = solve(self.case)["stop_shift"]
        self.assertGreater(report["stiffness_allowance_sqrtJ"], 0.)
        for first in (.9, 1.1):
            for second in (.8, 1.2):
                def balance(u):
                    def term(gap):
                        a = min(gap/u, 1.)
                        return 5.e6*u*(1.-a)**3*(1.+a)/6
                    return 1.e4*u+first*term(9.e-6)+second*term(9.4e-6)-.1
                u = brentq(balance, 9.e-6, 1.e-5, xtol=1.e-18)
                lo, hi = report["local"]["readings"]["extension"]["secant_m"]
                self.assertLess(lo, u)
                self.assertGreater(hi, u)

    def test_errors(self):
        for values in ([], [True], [1.], [-.1], [float("nan")]):
            with self.assertRaises(ValueError):
                solve(dict(self.case, stop_stiffness_relative_errors=values))
        del self.case["stops"][0]["gap_m"]
        with self.assertRaisesRegex(ValueError, "bilateral"):
            solve(self.case)
