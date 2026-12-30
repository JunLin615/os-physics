import json
from pathlib import Path
import unittest

import numpy as np
from scipy.optimize import brentq

from os_physics import solve


class SupportMode(unittest.TestCase):
    def setUp(self):
        case = json.loads((Path(__file__).parents[1]/"examples/stop_shift.json").read_text())
        case["stops"][0]["clip_P1"] = True
        case["stop_observations"].update(absolute=[[3, 1]], base=[[0, 1]])
        case.update(stop_support_error_m=[[i, 1.e-8] for i in (0, 6, 9)], stop_secant_segments=8)
        self.case = case

    def test_rigid_support(self):
        for joint in (False, True):
            if joint:
                self.case.update(stop_stiffness_relative_errors=[.05], stop_gap_errors_m=[5.e-9])
            report = solve(self.case)["stop_shift"]
            for offset in (-1.e-8, 5.e-9, 1.e-8):
                gap = 9.e-6-offset+(5.e-9 if joint else 0.)
                stiffness = 5.e6*(1.05 if joint else 1.)
                def balance(u):
                    a = gap/u
                    return 1.e4*u+stiffness*u*(1.-a)**3*(1.+a)/6-.1
                u = brentq(balance, gap, 1.e-5, xtol=1.e-18)
                for data in (report, report["local"], report["shared"]):
                    for name, value in (("extension", u), ("absolute", u+offset), ("base", offset)):
                        for key in ("interval_m", "secant_m"):
                            lo, hi = data["readings"][name][key]
                            self.assertLessEqual(lo, value)
                            self.assertGreaterEqual(hi, value)
                    lo, hi = data["equilibrium"][0]["active_area_m2"]
                    self.assertLess(lo, 5.e-5*(1-gap/u)**2)
                    self.assertGreater(hi, 5.e-5*(1-gap/u)**2)
            if not joint:
                lo, hi = report["shared"]["readings"]["absolute"]["secant_m"]
                self.assertLess(hi-lo, 8.e-9)

    def test_nonuniform_seat(self):
        errors = [[0, 1.e-8], [6, -2.e-8]]
        self.case.update(stop_support_error_m=errors)
        report = solve(self.case)["stop_shift"]["shared"]
        for factor in (-1., .25, 1.):
            trial = dict(self.case, fixed=[i for i in self.case["fixed"] if i not in (0, 6)],
                         prescribed_m=[[i, factor*d] for i, d in errors], stop_support_error_m=None)
            exact = solve(trial)
            for name in ("absolute", "extension"):
                value = exact["stop_shift"]["readings"][name]["computed_m"]
                lo, hi = report["readings"][name]["secant_m"]
                self.assertLess(lo, value)
                self.assertGreater(hi, value)

    def test_quadratic_prescribed_edge(self):
        del self.case["stops"][0]["clip_P1"]
        self.case.update(order=2, fixed=list(range(12)), stop_support_error_m=[[0, 2.e-8]],
                         stop_observations={"edge": [[12, 1]]})
        data = solve(self.case)["stop_shift"]["shared"]
        np.testing.assert_allclose(data["readings"]["edge"]["secant_m"], [-1.e-8, 1.e-8])

    def test_invalid(self):
        for terms in ([], [[3, 1.]], [[12, 0.]], [[0, float("inf")]]):
            with self.assertRaises(ValueError):
                solve(dict(self.case, stop_support_error_m=terms))
