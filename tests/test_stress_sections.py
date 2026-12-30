import math
import unittest

import numpy as np

from benchmarks.layer_sections import case
from os_physics import solve


def section(lo, hi, side="+"):
    return dict(frame="plate", lower_m=lo, upper_m=hi, side=side)


class Sections(unittest.TestCase):
    def test_cold(self):
        model = case(heated=False)
        model["stress_sections"]["thin"] = section(
            [.007, .005, 0], [.007, math.nextafter(.005, 1), .01])
        for name, row in solve(model)["mechanics"]["stress_sections"].items():
            x = row["lower_m"][0]
            expected = 350e6*x
            np.testing.assert_allclose(row["mean_stress_Pa"], [expected]+[0]*5, atol=2e-6)
            np.testing.assert_allclose(row["positive_normal_force_N"],
                                       [expected*row["area_m2"], 0, 0], atol=1e-10)
            self.assertGreater(row["area_m2"], 0)

    def test_transverse_cut_across_temperature_knots(self):
        model = case()
        options = model["mechanics"]
        options.update(order=1, fixed=list(range(36)), material_ids=[0]*12)
        model["stress_sections"] = dict(y=section([0, .004, 0], [.02, .004, .01]),
                                        z=section([0, 0, .003], [.02, .01, .003], "-"))
        # All displacement fixed. Piecewise linear source mean is 11 K.
        pressure = 7e10*1e-5*11/(1-2*.23)
        for name, row in solve(model)["mechanics"]["stress_sections"].items():
            self.assertEqual(row["axis"], name)
            np.testing.assert_allclose(row["mean_stress_Pa"], [-pressure]*3+[0]*3)
            np.testing.assert_allclose(row["positive_normal_force_N"],
                                       -pressure*.0002*np.eye(3)["xyz".index(name)])

    def test_sides_and_subdivision(self):
        model = case()
        for sign in "+-":
            for n in range(2):
                model["stress_sections"][str(n)+sign] = section(
                    [.01, n*.005, 0], [.01, (n+1)*.005, .01], sign)
        rows = solve(model)["mechanics"]["stress_sections"]
        self.assertGreater(abs(rows["full+"]["mean_stress_Pa"][0]
                               - rows["full-"]["mean_stress_Pa"][0]), 1e6)
        for sign in "+-":
            def force(name):
                return np.array(rows[name+sign]["positive_normal_force_N"])
            np.testing.assert_allclose(force("full"), force("0")+force("1"), atol=1e-10)

    def test_invalid(self):
        model = case()
        good = model["stress_sections"]["clamp+"]
        for bad in (dict(frame="other"), dict(side="-"), dict(side="both"),
                    dict(upper_m=[.01]*3), dict(lower_m=[0, -.001, 0]),
                    dict(lower_m=[0, False, 0]), dict(lower_m=[0, 0, .0025])):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                solve(dict(model, stress_sections={"cut": dict(good, **bad)}))
        del model["mechanics"]
        with self.assertRaisesRegex(ValueError, "mechanics"):
            solve(model)
