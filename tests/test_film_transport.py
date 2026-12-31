import unittest

import numpy as np

from os_physics import etalon, examples, hot_etalon


class Transport(unittest.TestCase):
    def test_axes(self):
        job = examples.load("analysis/hot_backing")
        optics = job["optics"]
        optics["packet"]["plane"].update(dx_nm=1e9,dy_nm=1e9)
        law = dict(source="synthetic",axis_rad=np.pi/4,delta_n=.023)
        job["spatial"] = dict(lateral=dict(principal=[law,None,None],slices=3,
                                           padding=3,tolerance=1e-13,max_rounds=350))
        job["steps"][0]["power_factor"] = 0
        r = hot_etalon.solve(**job)["final_unit_response"]
        a = etalon.solve(**optics)
        optics["layers"][0]["n"] += .023
        b = etalon.solve(**optics)
        for side in ("reflection","transmission"):
            u,v = complex(*a[side]),complex(*b[side])
            field = "reflected" if side=="reflection" else "transmitted"
            value = np.array(r[field+"_xy_V_m"])[:,0,0]
            np.testing.assert_allclose((value[:,0]+1j*value[:,1])/1e6,[u+v,u-v],atol=1e-10)
        self.assertAlmostEqual(2*r["absorbed_W"]/(a["absorbed_W"]+b["absorbed_W"]),1,places=10)
        self.assertEqual(len(r["layers"][0]["slice_absorbed_W"]),3)

    def test_moment(self):
        job = examples.load("analysis/hot_backing")
        backing = job["spatial"]["backing"]
        backing["structure"]["order"] = 2
        backing["membrane"] = dict(thickness_m=1e-7,stress_Pa=[1e8,0,0],
            elastic=dict(source="synthetic",E_Pa=70e9,nu=.23),offset_m=-5e-8)
        job["coupling"][0]["plane_stress_nu"] = .25
        job["spatial"]["lateral"] = dict(slices=2,padding=3,tolerance=1e-11,max_rounds=250)
        row = hot_etalon.solve(**job)["steps"][0]
        x = np.asarray(backing["structure"]["nodes_m"])
        m = row["backing"]["membrane"]
        # Virtual transverse displacement w = x^2/2, unit curvature.
        work = (x[:,0]**2 @ np.array(m["loads_N"])[:,2])/2
        for edge,f in m["midpoint_loads_N"]:
            work += x[edge,0].mean()**2*f[2]/2
        self.assertAlmostEqual(work/(-5e-8*1e-7*1e8*4e-12),1)
        np.testing.assert_allclose(m["force_N"],0,atol=1e-19)
        np.testing.assert_allclose(m["moment_Nm"],0,atol=1e-25)
        trace = np.array(row["backing"]["strain_xy"])[...,:2].sum(axis=-1)
        np.testing.assert_allclose(np.array(row["layers"][0]["thickness_m"])/5e-6-1,
                                   -trace/3,atol=2e-16)
        self.assertLess(abs(row["cavity"]["imbalance_W"]),1e-12)
