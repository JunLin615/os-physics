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

    def test_joint_raw_trial(self):
        self.case["check_raw"] = True
        self.case["calibration"]["delay_s"] = [.0143,.0143]
        rows = solve(self.case)["raw_trial"]
        for row, run in zip(rows,self.case["runs"]):
            self.assertEqual(row["status"],"witness")
            self.assertLess(row["exclusion_floor_K"],0.)
            # Check bead against independent direct endpoint quadratures.
            p,q = row["bead_phasor_K"]
            w = 2*pi*run["frequency_Hz"]
            for data,slack in zip(run["bead"],row["bead_slack_K"]):
                a,b,y,e,t = data
                means = [row["bead_dc_K"]+quad(lambda x:p*cos(w*x)-q*sin(w*x),
                                               a+d,b+d)[0]/(b-a) for d in (-t,t)]
                self.assertAlmostEqual(slack,e-max(min(means)-y,y-max(means)),places=11)

    def test_disks_can_hide_bad_sample(self):
        self.case["runs"][0]["span"][0][2] += .00006
        self.case["calibration"]["delay_s"] = [.0143,.0143]
        r = solve(dict(self.case,check_raw=True))
        self.assertTrue(r["calibration"]["trial"]["matches"])
        self.assertEqual(r["raw_trial"][0]["status"],"excluded")
        self.assertGreater(r["raw_trial"][0]["exclusion_floor_K"],2e-6)

    def test_phase_extrema(self):
        import numpy as np
        from os_physics.fin_tones import _arc
        z = np.array([1,-1,1j,-1j])
        lo,hi = _arc(z,pi/2)
        np.testing.assert_allclose(lo,[0,-1,-1,-1],atol=1e-15)
        np.testing.assert_allclose(hi,[1,0,1,1],atol=1e-15)

    def test_trial_required(self):
        with self.assertRaises(ValueError):
            solve(dict(self.case,check_raw=True,calibration=None))
