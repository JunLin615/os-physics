import json
from math import exp
from pathlib import Path
import unittest

from scipy.integrate import quad

from os_physics import solve
from os_physics.type_t import emf, temperature


class FinCodes(unittest.TestCase):
    def setUp(self):
        p = dict(span_m=[0,1], contact_W_K=1., lead_W_K=1., capacity_J_K=1.)
        rod = dict(length_m=1, axial_W_m_K=1., side_W_m_K=1., capacity_J_m_K=1.,
                   probes=[p])
        timer = dict(period_us=1000000,latency_us=[[0,0]],clear_us=[])
        self.case = dict(kind="fin_codes",rod=rod,timer=timer,times_us=[0,2000000],
                         power_W=[30.], ambient_C=-1., quantum_K=.01,
                         terms=[[0,0,-500000,1000000,-1],[0,0,1000000,1000000,1]])

    def test_analytic_voltage(self):
        result = solve(self.case)
        def bead(t):
            return -1.+15*((1-exp(-t))-(1-exp(-3*t))/3) if t>0 else -1.
        delta = 0.
        for i,start in enumerate((-.5,1.)):
            mean = quad(bead,start,start+1)[0]
            indicated = temperature(quad(lambda t: emf(bead(t)),start,start+1)[0])
            self.assertLess(indicated-mean, result["bias_bound_K"][i])
            self.assertGreater(indicated,mean)
            delta += (-1 if i==0 else 1)*indicated
            lo,hi = result["low"]["nominal_codes"][i]
            self.assertLessEqual(lo, round(indicated*100))
            self.assertGreaterEqual(hi, round(indicated*100))
        lo,hi = result["indication_contrast_K"]
        self.assertLess(lo,delta)
        self.assertGreater(hi,delta)

    def test_different_printed_outcomes(self):
        a = json.loads((Path(__file__).parents[1]/"examples/fin_codes.json").read_text())
        r = solve(a)
        self.assertGreater(r["indication_contrast_K"][0],0.)
        self.assertEqual(r["difference_codes"],[0,1])
        self.assertEqual(r["low"]["nominal_difference"],[1,1])
        self.assertEqual(r["high"]["nominal_difference"],[0,0])

    def test_constant(self):
        r = solve(dict(self.case,power_W=[0.]))
        self.assertEqual(r["bias_bound_K"], [0.,0.])
        self.assertEqual(r["high"]["nominal_difference"],[0,0])

    def test_input(self):
        for d in (dict(ambient_C=399.),dict(quantum_K=0.),dict(terms=[[0,0,0,1,1]])):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **d))

    def test_bead_drive_emf(self):
        # For unit rod and bead, total and difference decay at 1 and 3 /s.
        r = solve(dict(self.case,power_W=[2.],bead_power_W=[[12.]]))

        def bead(t):
            return -1.+7*(1-exp(-t))+5*(1-exp(-3*t))/3 if t>0 else -1.
        diff = 0.
        for i,start in enumerate((-.5,1.)):
            reading = temperature(quad(lambda t:emf(bead(t)),start,start+1)[0])
            diff += (-1 if i==0 else 1)*reading
            lo,hi = r["low"]["nominal_codes"][i]
            self.assertLessEqual(lo,round(reading*100))
            self.assertGreaterEqual(hi,round(reading*100))
        lo,hi = r["indication_contrast_K"]
        self.assertLess(lo,diff)
        self.assertGreater(hi,diff)

    def test_signed_bead_pulse_bounds(self):
        self.case.update(bead_power_W=[[-10.,3.]],power_W=[1.,-.5],
                         times_us=[0,700000,2000000])
        self.case["rod"]["probe_ranges"] = [dict(capacity_J_K=[.99,1.01])]
        self.case["timer"]["latency_us"] = [[0,10000]]
        r = solve(self.case)
        del self.case["rod"]["probe_ranges"]
        self.case["rod"]["probes"][0]["capacity_J_K"] = 1.01
        self.case["timer"]["latency_us"] = [[5000,5000]]
        trial = solve(self.case)
        lo,hi = r["mean_contrast_K"]
        a,b = trial["mean_contrast_K"]
        self.assertLess(lo,a)
        self.assertGreater(hi,b)

    def test_total_range(self):
        # Both sources individually pass the conservative temperature test.
        with self.assertRaises(ValueError):
            solve(dict(self.case,ambient_C=370.,bead_power_W=[[30.]]))
        with self.assertRaises(ValueError):
            solve(dict(self.case,bead_power_W=[[0.,1.]]))
