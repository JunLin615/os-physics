import json
from pathlib import Path
import unittest

import numpy as np
from scipy.optimize import linprog

from os_physics import solve
from os_physics.type_t import emf


class Change(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]
                                / "examples/type_t_change.json").read_text())

    def test_common_chain(self):
        row = solve(self.case)["contrast"]
        self.assertLess(row["independent_K"][0],0)
        self.assertGreater(row["difference_K"][0],.042)
        self.assertLess(row["difference_K"][1],.150)
        self.case["terminal_history"]["contrast"]["panels"] *= 2
        tighter = solve(self.case)["contrast"]
        self.assertAlmostEqual(tighter["interpolation_K"]*4,row["interpolation_K"])
        for x,y in tighter["witnesses_C"]:
            self.assertLessEqual(row["difference_K"][0], y-x)
            self.assertGreaterEqual(row["difference_K"][1], y-x)

    def test_polygon_support(self):
        # Explicit inverse gain, scaled offset, five terminal potentials
        # and two independent hot potentials. Compare support on each edge
        # normal and between normals with the projected polygon.
        h,z,r0,r1,r2,r3,r4,x,y = np.eye(9)
        rows, limits = [z-50*h,-z-50*h], [0,0]
        for a,b,dt in [(r0,r1,10),(r1,r2,1),(r2,r3,9),(r3,r4,20)]:
            rows.extend([b-a,a-b])
            limits.extend([.2*dt]*2)
        for t,lo,hi,u in [(25,-1,1,r0),(50,1042,1046,r3)]:
            rows.extend([lo*h+z+u,-hi*h-z-u])
            limits.extend([emf(t),-emf(t)])
        for v,r,lo,hi in [(x,r1,499,501),(y,r2,503,505)]:
            rows.extend([lo*h+z+r-v,v-hi*h-z-r])
            limits.extend([0,0])
        box = [(1/1.01,1/.99),(None,None),(emf(24.9),emf(25.1))]
        box.extend([(emf(20),emf(30))]*3+[(emf(24.95),emf(25.05))]+[(None,None)]*2)
        p = np.array(solve(self.case)["contrast"]["polygon_uV"])
        edges = np.roll(p,-1,axis=0)-p
        normals = edges[:,::-1]*[1,-1]
        for a,b in np.vstack((normals,normals+np.roll(normals,-1,axis=0))):
            lp = linprog(-a*x-b*y, rows, limits, bounds=box)
            self.assertTrue(lp.success)
            self.assertAlmostEqual(-lp.fun, max(p @ [a,b]), places=7)

    def test_synchronous(self):
        self.case["terminal_history"]["times_s"]["after"] = 10
        self.case["queries_uV"] = dict(before=[500,500],after=[500,500])
        row = solve(self.case)["contrast"]
        self.assertTrue(all(x==y for x,y in row["polygon_uV"]))
        self.assertTrue(all(x==y for x,y in row["witnesses_C"]))
        self.case["queries_uV"]["after"] = [1e6,1e6]
        self.assertIsNone(solve(self.case)["contrast"]["difference_K"])

    def test_invalid(self):
        params = self.case["terminal_history"]["contrast"]
        for changes in [dict(panels=False),dict(first="after"),dict(second="missing")]:
            self.case["terminal_history"]["contrast"] = dict(params, **changes)
            with self.assertRaises(ValueError):
                solve(self.case)
