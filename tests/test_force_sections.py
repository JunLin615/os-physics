import unittest
import numpy as np

from os_physics import solve
from benchmarks.crystal_rail import model


class ForceSections(unittest.TestCase):
    def test_cubic_moment(self):
        # Horizontal cut z=0.5, σzz=-100x². Triangle legs 1/2.
        material = dict(E_Pa=1e6,nu=0,alpha_per_K=0,
                        alpha_law=dict(slope_per_K2=2e-6,range_delta_K=[0,10]))
        plane = dict(origin_m=[0,0,.5],normal=[0,0,2],side="plus")
        c = dict(kind="solid",frame="bench",fixed=list(range(12)),materials=[material],
                 nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],delta_K=[0,10,0,0],
                 material_ids=[0],tetrahedra=[[0,1,2,3]],
                 force_sections=dict(cut=plane,shift=dict(plane,origin_m=[1,0,.5]),
                                     reverse=dict(plane,normal=[0,0,-1])))
        for order in (1,2):
            s = solve(dict(c,order=order))["force_sections"]
            F = -100*.5**4/12
            np.testing.assert_allclose(s["cut"]["force_N"],[0,0,F])
            np.testing.assert_allclose(s["cut"]["moment_Nm"],[.1*F,-.3*F,0])
            np.testing.assert_allclose(s["shift"]["moment_Nm"],[.1*F,.7*F,0])
            np.testing.assert_allclose(s["reverse"]["moment_Nm"],[-.1*F,.3*F,0])

    def test_oblique(self):
        r = solve(model(2))
        for side in ("plus","minus"):
            f = r["structure"]["force_sections"][side]
            h = r["heat_sections"][side]
            self.assertAlmostEqual(f["area_m2"],h["area_m2"])
            self.assertAlmostEqual(f["area_m2"],1e-4*1.25**.5)
            self.assertLess(abs(f["force_N"][1]+2450),100)
            np.testing.assert_allclose(f["moment_Nm"],[2450*.02/3,0,-14],atol=1)
