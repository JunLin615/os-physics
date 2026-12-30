import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.fin_impedance import _wire


class Sections(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/fin_sections.json").read_text())
        self.first = self.case["probes"][0]
        self.sections = self.first["lead_sections"]

    def test_order(self):
        direct = solve(self.case)["windows"]
        self.sections.reverse()
        reverse = solve(self.case)["windows"]
        self.assertGreater(reverse[0]["mean_K"][1]-direct[0]["mean_K"][1],.018)
        self.assertLess(reverse[-1]["mean_K"][1]-direct[-1]["mean_K"][1],-.007)

    def test_uniform_split(self):
        for s in (0.,1j,-3+4j):
            expected = _wire(s,.01,.02,.03)
            for n in (2,5,10):
                segment = (.01*n,.02/n,.03/n)
                y = _wire(s,*segment,[segment]*(n-1))
                self.assertAlmostEqual(y,expected,places=13)

    def test_independent_ladder(self):
        # Place half of each lumped shunt at each end of its axial resistor.
        parts = [(1.,0.,0.),(.5,.4,.3),(.8,.7,0.)]
        for s in (0.,1j,-.4+2j):
            n = 1024
            y = None
            for k,c,h in reversed(parts):
                q = (s*c+h)/(2*n)
                for _ in range(n):
                    y = q+1/(1/(n*k)+(0 if y is None else 1/(y+q)))
            self.assertLess(abs(y-_wire(s,*parts[0],parts[1:])),2e-7)

    def test_bounds(self):
        self.case["windows_s"] = [[0,10]]
        bounds = [dict(lead_sections=[dict(lead_capacity_J_K=[.026,.028]),
                                      dict(lead_W_K=[.0019,.0021])]),{}]
        row = solve(dict(self.case,probe_ranges=bounds))["windows"][0]
        for c,b in ((.026,.0021),(.028,.0019)):
            self.sections[0]["lead_capacity_J_K"] = c
            self.sections[1]["lead_W_K"] = b
            actual = solve(self.case)["windows"][0]["mean_K"]
            self.assertTrue(np.all(abs(np.array(actual)-row["mean_K"])<row["parameter_bound_K"]))

    def test_invalid(self):
        for bad in (dict(lead_W_K=.001),dict(lead_sections=[]),dict(lead_sections=[{}])):
            with self.assertRaises(ValueError):
                solve(dict(self.case,probe_ranges=[bad,{}]))
        self.first["lead_W_K"] = .002
        with self.assertRaises(ValueError):
            solve(self.case)
