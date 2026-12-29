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

    def test_loaded_end(self):
        # All external forces on the positive half come from the tip.
        # Its load has a nonzero shear moment and the base has springs.
        c = dict(kind="solid",frame="bench",fixed=[],order=2,
                 nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],
                 tetrahedra=[[0,1,2,3]],material_ids=[0],
                 materials=[dict(E_Pa=1e9,nu=.2,alpha_per_K=1e-5)],
                 foundations=[dict(faces=[[0,1,2]],stiffness_N_m3=1e8)],
                 delta_K=[0,3,2,10],loads_N=[[0,0,0]]*3+[[1,2,3]],
                 force_sections=dict(cut=dict(origin_m=[0,0,.2],normal=[0,0,1],side="plus")))
        s = solve(c)["force_sections"]["cut"]
        np.testing.assert_allclose(s["nodal_force_N"],[1,2,3],atol=1e-9)
        np.testing.assert_allclose(s["nodal_moment_Nm"],[-1.6,.8,0],atol=1e-9)

    def test_rail_balance(self):
        for order in (1,2):
            c = model(2,order)
            r = solve(c)["structure"]
            x = np.array(c["structure"]["nodes_m"])
            reactions = np.array(r["reaction_N"])
            if order == 2:
                x = np.vstack((x,x[r["mid_edges"]].mean(axis=1)))
                reactions = np.vstack((reactions,r["mid_reaction_N"]))
            on_rail = np.isclose(x[:,1]-.5*x[:,2],.01)
            f = reactions[on_rail]
            for cut in r["force_sections"].values():
                np.testing.assert_allclose(cut["nodal_force_N"][1],f[:,1].sum(),atol=1e-8)
                # The x,z reactions along the base also contribute to the moment.
                y = x[:,1]-.5*x[:,2]
                positive = y > .005+1e-14 if cut["side"] == "plus" else y >= .005-1e-14
                expected = np.cross(x[positive]-cut["origin_m"],reactions[positive]).sum(axis=0)
                np.testing.assert_allclose(cut["nodal_moment_Nm"],expected,atol=1e-9)
