import json
from pathlib import Path
import unittest

import numpy as np
from scipy.optimize import linprog

from os_physics import solve
from os_physics.type_t import emf


class TerminalDrift(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/type_t_drift.json").read_text())

    def test_fixed(self):
        history = self.case["terminal_history"]
        history.update(slew_uV_s=0, checks_s_C=[])
        fixed = solve(dict(self.case, terminal_history=None))
        result = solve(self.case)
        self.assertEqual(fixed["gain"], result["gain"])
        self.assertEqual(result["holdouts"], fixed["holdouts"])
        self.assertFalse(result["joint_compatible"])
        self.assertEqual(result["queries"]["unknown"]["hot_C"],
                         fixed["queries"]["unknown"]["hot_C"])

    def test_witness(self):
        result = solve(self.case)
        self.assertTrue(result["joint_compatible"])
        query = result["queries"]["unknown"]
        spec = self.case["terminal_history"]
        for i,w in enumerate(query["witnesses"]):
            g,b = w["gain"],w["offset_uV"]
            path = dict(w["terminal_s_uV"])
            for t,c,d in spec["checks_s_C"]:
                self.assertLessEqual(emf(c),path[t])
                self.assertLessEqual(path[t],emf(d))
            for (x,y),(u,v) in zip(w["terminal_s_uV"],w["terminal_s_uV"][1:]):
                self.assertLessEqual(abs(y-v), spec["slew_uV_s"]*(u-x)+1e-10)
            for k,row in self.case["standards"].items():
                y = g*(emf(row["hot_C"][0])-path[spec["times_s"][k]])+b
                self.assertLessEqual(row["reading_uV"][0]-1e-10,y)
                self.assertLessEqual(y,row["reading_uV"][1]+1e-10)
            y = g*(query["hot_emf_uV"][i]-path[10])+b
            self.assertAlmostEqual(y,self.case["queries_uV"]["unknown"][i])

    def test_explicit_lp(self):
        # Variables h=1/g, z=-b/g and four independent terminal EMFs.
        h,z,r0,r1,r2,r4 = np.eye(6)
        rows, bounds = [], []
        for a,b,dt in [(r0,r1,10),(r1,r2,10),(r2,r4,20)]:
            rows.extend([b-a,a-b])
            bounds.extend([.2*dt]*2)
        for t, reading, u in [(25,[-1,1],r0),(50,[1042,1046],r2)]:
            rows.extend([reading[0]*h+z+u,-reading[1]*h-z-u])
            bounds.extend([emf(t),-emf(t)])
        rows.extend([z-50*h,-z-50*h])
        bounds.extend([0,0])
        box = [(1/1.01,1/.99),(None,None),(emf(24.9),emf(25.1)),
               (emf(20),emf(30)),(emf(20),emf(30)),(emf(24.95),emf(25.05))]
        query = solve(self.case)["queries"]["unknown"]
        for i,sign in enumerate([1,-1]):
            c = sign*((499+2*i)*h+z+r1)
            lp = linprog(c, rows, bounds, bounds=box)
            self.assertTrue(lp.success)
            self.assertAlmostEqual(sign*lp.fun,query["hot_emf_uV"][i])

    def test_mark_conflict(self):
        spec = self.case["terminal_history"]
        spec["checks_s_C"] = [[0,25,25],[10,26,26]]
        self.assertFalse(solve(self.case)["feasible"])
        spec.update(slew_uV_s=5)
        self.assertTrue(solve(self.case)["feasible"])
        self.case["queries_uV"]["unknown"] = [1e6,1e6]
        self.assertIsNone(solve(self.case)["queries"]["unknown"]["hot_C"])

    def test_invalid(self):
        for change in [dict(times_s={}),dict(slew_uV_s=-1),dict(checks_s_C=[[1,2]])]:
            history = dict(self.case["terminal_history"], **change)
            with self.assertRaises(ValueError):
                solve(dict(self.case,terminal_history=history))
