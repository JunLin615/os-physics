import json
from pathlib import Path
import unittest
from itertools import product

import numpy as np
from scipy.optimize import brentq

from os_physics import solve

SIGMA = 5.670374419e-8


class Radiation(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/radiation.json").read_text())
        self.patch = self.case["radiation"][0]

    def test_uniform(self):
        result = solve(self.case)
        exact = (300**4 + 1/(.005*.8*SIGMA))**.25
        np.testing.assert_allclose(result["temperature_K"], exact, rtol=1e-12)
        self.assertAlmostEqual(result["radiation"][0]["heat_W"], 1)
        self.assertLess(abs(result["balance_W"]), 1e-11)
        self.case["thermal_baths"] = [dict(faces=self.patch["faces"], h_W_m2K=5, bath_K=310)]
        combined = solve(self.case)
        expected = brentq(lambda t: .005*(5*(t-310)+.8*SIGMA*(t**4-300**4))-1, 300, 400)
        np.testing.assert_allclose(combined["temperature_K"], expected, rtol=1e-12)
        self.assertLess(abs(combined["balance_W"]), 1e-11)

    def test_exact_face(self):
        # Multinomial expansion and simplex moments give 1/15 for
        # every monomial in the face average of a fourth power.
        self.case["fixed_K"] = {"0": 200, "1": 400, "2": 600, "3": 500}
        result = solve(self.case)
        avg = sum(200**i*400**j*600**(4-i-j) for i,j in product(range(5), repeat=2)
                  if i+j <= 4)/15
        self.assertAlmostEqual(result["radiation"][0]["heat_W"], .005*.8*SIGMA*(avg-300**4))
        self.assertLess(abs(result["balance_W"]), 1e-12)

    def test_pulse(self):
        # Prescribe three nodes. N0 = u has marginal density 2(1-u)
        # on this face. Solve the one remaining scalar equation by bisection.
        from scipy.integrate import quad
        self.case.update(times_s=[0, 20, 60], initial_K=[300]*4, fixed_K={"1":300, "2":300, "3":300},
                         capacity_J_m3K=[1e5], power_scale=[1, 0])
        self.patch["surroundings_K"] = [350, 250]
        result = solve(self.case)
        prev = 300
        for i, (dt, bath, power) in enumerate([(20, 350, 1), (40, 250, 0)]):
            def residual(t):
                integral = quad(lambda u: 2*(1-u)*u*((300+u*(t-300))**4-bath**4), 0, 1)[0]
                return (.005*.8*SIGMA*integral + .05*(t-300)
                        + 1e5*.001/24*(t-prev)/dt - power/3)
            prev = brentq(residual, 200, 400)
            self.assertAlmostEqual(result["history_K"][i+1][0], prev)
            row = result["intervals"][i]
            self.assertLess(abs(row["imbalance_J"]), 1e-10)
            self.assertGreater(row["radiation_J"][0]*(-1 if i == 0 else 1), 0)

    def test_validation(self):
        for changes in [dict(emissivity=1.2), dict(surroundings_K=-300), dict(faces=[[0, 1, 2]]),
                        dict(faces=[[0, 2, 1]]*2)]:
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                solve(dict(self.case, radiation=[dict(self.patch, **changes)]))
