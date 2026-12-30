import unittest

import numpy as np
from scipy.optimize import linprog

from os_physics import solve
from os_physics.type_t import emf


class Residual(unittest.TestCase):
    def setUp(self):
        self.case = dict(kind="type_t_calibration",source="synthetic",
                         reference_C=[0,0],gain=[1,1],offset_uV=[-10,10],diagnose=True,
                         standards={"first":dict(hot_C=[0,0],reading_uV=[0,0]),
                                    "second":dict(hot_C=[0,0],reading_uV=[4,4])})

    def test_disjoint(self):
        bad = solve(self.case)
        self.assertFalse(bad["feasible"])
        self.assertEqual(bad["residual"]["exact_extra_uV"],"2")
        self.assertEqual(bad["residual"]["lower_active"],["second"])
        self.assertEqual(bad["residual"]["upper_active"],["first"])
        fixed = solve(dict(self.case,offset_uV=[0,0]))
        self.assertEqual(fixed["residual"]["minimum_extra_uV"],4)
        self.assertEqual(fixed["residual"]["upper_active"],[None])

    def test_no_leak(self):
        a,b = self.case["standards"].values()
        held = solve(dict(self.case,standards={"a":a},holdouts={"b":b}))
        self.assertEqual(held["residual"]["minimum_extra_uV"],0)
        self.assertFalse(held["joint_compatible"])
        self.assertNotIn("residual",solve(dict(self.case,diagnose=False)))
        with self.assertRaises(ValueError):
            solve(dict(self.case,terminal_history={}))

    def test_three_variable_lp(self):
        rng = np.random.default_rng(828)
        for _ in range(20):
            train = {}
            # c = b - g R. c >= -30 - g E(26), c <= 30 - g E(24).
            rows = [[-emf(26),-1,0],[emf(24),1,0]]
            rhs = [30,30]
            for i in range(7):
                t = float(rng.uniform(-50,150))
                y = float(emf(t)-emf(25)+rng.uniform(-10,10))
                train[str(i)] = dict(hot_C=[t-.02,t+.02],reading_uV=[y-.1,y+.1])
                rows.extend([[emf(t-.02),1,-1],[-emf(t+.02),-1,-1]])
                rhs.extend([y+.1,-y+.1])
            lp = linprog([0,0,1],rows,rhs,bounds=[(.99,1.01),(None,None),(0,None)])
            self.assertTrue(lp.success)
            fit = solve(dict(self.case,reference_C=[24,26],gain=[.99,1.01],
                             offset_uV=[-30,30],standards=train))["residual"]
            self.assertAlmostEqual(lp.fun,fit["minimum_extra_uV"])
            g = fit["gain"]
            v = [g,fit["offset_uV"]-g*emf(fit["reference_C"]),fit["minimum_extra_uV"]]
            self.assertTrue(np.all(np.array(rows)@v<=np.array(rhs)+1e-8))
