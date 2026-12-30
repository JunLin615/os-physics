import json
from math import pi,cos,sin
from pathlib import Path
import unittest

from scipy.integrate import quad

from os_physics import solve


class Tones(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/fin_tones.json").read_text())

    def test_clock(self):
        r = solve(self.case)["calibration"]
        self.assertTrue(r["trial"]["matches"])
        branch, = r["branches"]
        l,h = branch["delay_s"]
        self.assertTrue(l<.0143<h)

    def test_independent_integral(self):
        run = self.case["runs"][0]
        for j,row in enumerate(run["bead"]):
            a,b,_,error,dt = row
            t = (-1)**j*dt
            y = quad(lambda x: 3+cos(2*pi*x)+.5*sin(2*pi*x),a+t,b+t)[0]/(b-a)
            row[2] = y+(-1)**j*error
        x,y,r = solve(self.case)["runs"][0]["bead"]["phasor_K"]
        self.assertLess(abs(complex(x,y)-(1-.5j)),r)

    def test_blind(self):
        self.case["runs"][0]["span"] = [[i,i+1,3.,0.,0.] for i in range(4)]
        self.assertEqual(solve(self.case)["calibration"]["status"],"unresolved_inputs")

    def test_zero(self):
        for row in self.case["runs"][0]["bead"]:
            row[2] = 0.
        self.assertEqual(solve(self.case)["runs"][0]["status"],"unresolved_denominator")
