from fractions import Fraction as F
import json
from pathlib import Path
import unittest

import numpy as np
from scipy.optimize import linprog

from os_physics import solve
from os_physics.type_t import emf


def case(name):
    return json.loads((Path(__file__).resolve().parents[1]/"examples"/(name+".json")).read_text())


class Shift(unittest.TestCase):
    def test_gap(self):
        out = solve(case("type_t_shift"))
        gap = F(emf(25.2)-emf(25))/4
        self.assertEqual(out["shift_s"],[["-5",str(-gap)],[str(gap),"5"]])
        self.assertEqual(out["holdouts"]["early"]["shift_s"],out["shift_s"][1:])
        self.assertEqual(out["holdouts"]["late"]["shift_s"],out["shift_s"][:1])
        self.assertFalse(out["joint_compatible"])
        self.assertEqual(out["joint_shift_s"],[])

    def test_known_time(self):
        data = case("type_t_drift")
        history = data["terminal_history"]
        for delta in [-1.,0.,3.]:
            old = solve(dict(data,terminal_history=dict(history,times_s={
                k:t+delta for k,t in history["times_s"].items()})))
            new = solve(dict(data,terminal_history=dict(history,shift_s=[delta,delta])))
            self.assertEqual(new["gain"],old["gain"])
            self.assertEqual(new["queries"]["unknown"]["hot_C"],old["queries"]["unknown"]["hot_C"])
            self.assertEqual(new["joint_compatible"],old["joint_compatible"])
            for k,v in old["holdouts"].items():
                self.assertEqual(new["holdouts"][k]["compatible"],v["compatible"])

    def test_explicit_knots(self):
        # Independent LP with actual terminal EMFs at all five times.
        data = case("type_t_drift")
        history = data["terminal_history"]
        history["shift_s"] = [-6,4]
        row = solve(data)["queries"]["unknown"]
        for j,y in enumerate([499,501]):
            sign = 1-2*j
            values = []
            for lo,hi in [(-6,0),(0,4)]:
                h,z,delta,bath,warm,sample,left,right = np.eye(8)
                times = [0,20,10,0,40]
                terms = [bath,warm,sample,left,right]
                A = [z-50*h,-z-50*h]
                b = [0,0]
                for x,t,low,high in [(bath,25,-1,1),(warm,50,1042,1046)]:
                    A.extend([z+x+low*h,-z-x-high*h])
                    b.extend([emf(t),-emf(t)])
                for i,x in enumerate(terms):
                    for k in range(i):
                        dt = times[i]-times[k]
                        scale = int(i<3)-int(k<3)
                        slope = .2*np.sign(dt+scale*(lo+hi)/2)
                        for direction in [-1,1]:
                            A.append(direction*(x-terms[k])-slope*scale*delta)
                            b.append(slope*dt)
                bounds = [(1/1.01,1/.99),(None,None),(lo,hi)]+[(emf(20),emf(30))]*3
                bounds += [(emf(24.9),emf(25.1)),(emf(24.95),emf(25.05))]
                lp = linprog(sign*(h*y+z+sample),A,b,bounds=bounds)
                self.assertTrue(lp.success)
                values.append(lp.fun)
            self.assertAlmostEqual(row["hot_emf_uV"][j],sign*min(values))
            witness = row["witnesses"][j]
            t,r = np.array(witness["terminal_s_uV"]).T
            self.assertTrue(np.all(abs(np.diff(r))<=.2*np.diff(t)+1e-10))
            v = np.interp(10+float(F(witness["shift_s"])),t,r)
            self.assertAlmostEqual(v+(y-witness["offset_uV"])/witness["gain"],sign*min(values))

    def test_invalid(self):
        data = case("type_t_shift")
        h = data["terminal_history"]
        for v in (None,True,[0],[2,1]):
            with self.assertRaises(ValueError):
                solve(dict(data,terminal_history=dict(h,shift_s=v)))
        h["shift_s"] = [-1,1]
        self.assertFalse(solve(data)["feasible"])
