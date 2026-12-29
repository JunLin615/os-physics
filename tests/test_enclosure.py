import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.thermal import SIGMA


class EnclosureTests(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1] /
                                "examples/thermal_cavity.json").read_text())
        self.cavity = self.case["enclosures"][0]

    def test_concentric_spheres(self):
        r = solve(self.case)
        resistance = 1/.6 + .25*(1/.4-1)
        self.assertAlmostEqual(r["temperature_K"][0], (300**4+resistance/(.01*SIGMA))**.25)
        self.assertAlmostEqual(r["sink_W"][1], 1)
        self.assertEqual(r["link_W"], [])
        self.assertAlmostEqual(r["enclosures"][0]["pair_W"][0], 1)

    def test_three_faces_via_reflection(self):
        # Equal patches see a common gray wall twice their area.
        self.cavity.update(nodes=[0, 1, 2], area_m2=[1, 1, 2], emissivity=[1, 1, .4],
                           view_factors=[[0, 0, 1], [0, 0, 1], [.5, .5, 0]])
        self.case.update(power_W=[0]*3, fixed_K={"0":400, "1":300, "2":350})
        r = solve(self.case)
        wall = SIGMA*(.4*350**4+.3*(400**4+300**4))
        a, b = wall-SIGMA*400**4, wall-SIGMA*300**4
        np.testing.assert_allclose(r["sink_W"], [a, b, -a-b])
        self.assertGreater(r["enclosures"][0]["pair_W"][0], 0)

    def test_isolated_transient(self):
        self.case.update(fixed_K={}, power_W=[0, 0])
        with self.assertRaisesRegex(ValueError, "unanchored"):
            solve(self.case)
        self.case.update(times_s=[0, 1, 5], capacity_J_K=[2, 3], initial_K=[400, 300])
        r = solve(self.case)
        self.assertGreater(r["temperature_K"][1], 300)
        for interval in r["intervals"]:
            self.assertAlmostEqual(interval["stored_J"], 0)
            self.assertEqual(interval["environment_J"], 0)

    def test_coverage(self):
        for row in ([.5, .5], [.25, .5], [-1, 2]):
            self.cavity["view_factors"][1] = row
            with self.assertRaises(ValueError):
                solve(self.case)
