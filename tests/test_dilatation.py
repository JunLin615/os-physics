import json
from pathlib import Path
from unittest import TestCase

import numpy as np

from os_physics import solve


class Dilatation(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/solid.json").read_text())
        self.law = dict(slope_per_K2=1e-6, range_delta_K=[-20, 20])
        self.case["materials"][0]["alpha_law"] = self.law

    def test_free_heating_and_cooling(self):
        for t in (-10, 10):
            for order in (1, 2):
                r = solve(dict(self.case, order=order, delta_K=[t]*4))
                exact = np.array(self.case["nodes_m"])*(2e-5*t + .5e-6*t*t)
                np.testing.assert_allclose(r["displacement_m"], exact, atol=1e-18)
                np.testing.assert_allclose(r["stress_Pa"], 0., atol=1e-6)

    def test_gradient_virtual_work(self):
        # dT = 10*x/L. Average (x/L)^j is 6 j!/(3+j)!.
        for order in (1, 2):
            r = solve(dict(self.case, fixed=list(range(12)), delta_K=[0, 10, 0, 0], order=order))
            points, f = np.array(self.case["nodes_m"]), np.array(r["reaction_N"])
            if order == 2:
                points = np.vstack([points, points[r["mid_edges"]].mean(axis=1)])
                f = np.vstack([f, r["mid_reaction_N"]])
            scale = -7e10/(1-2*.25)
            V, L = .01**3/6, .01
            x = points[:, 0]
            self.assertAlmostEqual(r["stress_Pa"][0][0], scale*(2e-5*2.5 + .5e-6*2.5**2))
            self.assertAlmostEqual(x @ f[:, 0], V*scale*(2e-4/4 + 5e-5/10))
            if order == 2:
                self.assertAlmostEqual((x*x/(2*L)) @ f[:, 0], V*scale*(2e-4/10 + 5e-5/20))

    def test_range(self):
        for limits in ([1, 20], [-20, 5], [0, 0]):
            self.law["range_delta_K"] = limits
            with self.assertRaisesRegex(ValueError, "alpha_law"):
                solve(self.case)
