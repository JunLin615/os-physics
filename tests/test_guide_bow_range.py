import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.guide_bow import _excess


class BowRange(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
        self.case["degree"] = 4

    def test_arbitrary_spring(self):
        rng = np.random.default_rng(58)
        x,z = rng.normal(size=(2,2,100))
        for lo,hi in ((.1,3.),(.75,1.),(1.,1.5)):
            # Maximize separately at each node, shared by the two directions.
            def term(g):
                return ((g-1)*x**2+(1/g-1)*z**2).sum(axis=0)
            same = max(term(lo).sum(),term(hi).sum())
            mixed = np.maximum(term(lo),term(hi)).sum()
            self.assertAlmostEqual(_excess(x,z,lo,hi,False),same)
            self.assertGreaterEqual(_excess(x,z,lo,hi,True),mixed)
        self.assertAlmostEqual(_excess(x,np.zeros_like(z),0.,3.,True),2*np.sum(x*x))

    def test_fixed(self):
        case = dict(self.case,uncertainty=dict(normal_N_m3=[[2.e12]*2,[5.e12]*2]))
        result = solve(case)
        np.testing.assert_allclose(result["uncertainty"]["bow_rad"],result["bow_rad"],rtol=1.e-13)

    def test_order_and_thermal_corners(self):
        u = dict(delta_K=[[6.1,6.2],[2.7,2.8]],tangent_N_m3=[[1.9e15,2.1e15],[2.e12,2.e12]],
                 normal_N_m3=[[1.9e12,2.1e12],[4.e12,6.e12]])
        first = solve(dict(self.case,uncertainty=u))["uncertainty"]
        second = solve(dict(self.case,uncertainty=dict(u,spatial=True)))["uncertainty"]
        lo,hi = second["bow_rad"]
        self.assertLessEqual(lo,first["bow_rad"][0])
        self.assertGreaterEqual(hi,first["bow_rad"][1])
        self.assertEqual(len(second["corner_bow_rad"]),4)
        point = solve(dict(self.case,delta_K=[6.13,2.73],tangent_N_m3=[1.95e15,2.e12],
                           normal_N_m3=[2.e12,5.6e12],degree=5))["bow_rad"]
        self.assertLess(lo,point[0])
        self.assertGreater(hi,point[1])

    def test_free_limit(self):
        out = solve(dict(self.case,tangent_N_m3=[0.,2.e12],
                         uncertainty=dict(tangent_N_m3=[[0.,2.e15],[2.e12]*2])))
        lo,hi = out["uncertainty"]["bow_rad"]
        self.assertLess(lo,-34.8e-6)
        self.assertGreater(hi,-23.e-6)

    def test_invalid(self):
        for u in (dict(tangent_N_m3=[[-1,1.e16],[0,2.e12]]),dict(delta_K=[[0,3],[2,3]]),
                  dict(normal_N_m3=[[0.,2.e12],[4.e12,5.e12]]),dict(spatial=1)):
            with self.assertRaises(ValueError):
                solve(dict(self.case,degree=3,uncertainty=u))
