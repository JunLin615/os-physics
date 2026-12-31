import unittest
import numpy as np
from os_physics import solid_loop


class JacketAudit(unittest.TestCase):
    def test_closed(self):
        job = solid_loop.example()
        p = [[0,0,0],[.03,0,0],[0,.009,0],[0,0,.009]]
        faces = [(0,2,1),(0,1,3),(0,3,2),(1,2,3)]
        job.update(audit_m=1e-14,jackets=[dict(body="base",node=0,h_W_m2K=100,
                   vertices_m=[p[i] for i in row]) for row in faces])
        a = solid_loop.solve(**job)["jacket_audit"]["base"]
        v = .03*.009**2/6
        self.assertAlmostEqual(a["signed_volume_m3"],v,places=16)
        np.testing.assert_allclose(a["signed_cell_m3"],v*np.array([19,7,1])/27)
        job["jackets"].pop()
        self.assertIsNone(solid_loop.solve(**job)["jacket_audit"]["base"]["signed_volume_m3"])

    def test_overlap(self):
        job = solid_loop.example()
        job.update(audit_m=1e-14,jackets=[dict(body="base",node=0,h_W_m2K=100,
                   vertices_m=[[x,0,0],[x+.02,0,0],[x,.01,0]]) for x in (0,.01)])
        a = solid_loop.solve(**job)["jacket_audit"]["base"]
        self.assertAlmostEqual(a["overlaps"][0]["area_m2"],.01*.005/2)
        self.assertEqual(a["removed_m3"],0)

    def cut(self):
        job = solid_loop.example()
        job["bodies"].pop("plate")
        job["bodies"]["base"]["grid"].update(generation_W_m3=1.e6)
        p = [[.002,.001,.001],[.026,.001,.001],[.002,.007,.001],[.002,.001,.007]]
        faces = [(0,2,1),(0,1,3),(0,3,2),(1,2,3)]
        job.update(interfaces=[],heaters=[],audit_m=1e-14,subtract_jackets=True,
                   jackets=[dict(body="base",node=0,h_W_m2K=100,
                            vertices_m=[p[i] for i in row]) for row in faces])
        return job

    def test_cut_balance(self):
        job = self.cut()
        r = solid_loop.solve(**job)
        report = r["jacket_audit"]["base"]
        # Similar tetrahedra on the far side of x=10,20 mm.
        cap = 1+np.diff(.144*np.array([1.,2/3,1/4,0.])**3)
        g = .1*(1-.18*np.array([2/3,1/4])**2)
        self.assertAlmostEqual(report["removed_m3"],.144e-6,places=17)
        np.testing.assert_allclose(report["solid_fraction"],cap)
        np.testing.assert_allclose([p["fraction"] for p in report["conducting_faces"]],g/.1)
        self.assertAlmostEqual(r["totals"]["input_J"],2*sum(cap))
        step = r["steps"][0]["thermal"]
        t = np.array(r["history_K"][1][:3])
        outgoing = np.bincount(np.array(r["patch_nodes"])[:,0],weights=step["patch_W"])
        np.testing.assert_allclose(cap*(t-300)/.5,cap-outgoing+np.diff(np.r_[0.,g*np.diff(t),0.]))

    def test_invalid_cut(self):
        job = self.cut()
        job["jackets"].pop()
        with self.assertRaisesRegex(ValueError,"closed"):
            solid_loop.solve(**job)
        job["jackets"][0]["vertices_m"].reverse()
        with self.assertRaisesRegex(ValueError,"convex"):
            solid_loop.solve(**job)

    def test_table_and_contact_on_each_axis(self):
        job = self.cut()
        grid = job["bodies"]["base"]["grid"]
        grid["contacts"] = [[0,1,.001]]
        expected = solid_loop.solve(**job)
        del grid["k_W_mK"], grid["capacity_J_m3K"]
        grid["materials"] = dict(all=dict(nodes=[0,1,2],density_kg_m3=2000,
            k_W_mK=dict(source="synthetic",csv_text="T_K,k_W_mK\n290,10\n310,10"),
            cp_J_kgK=dict(source="synthetic",csv_text="T_K,cp_J_kgK\n290,500\n310,500")))
        for _ in range(3):
            grid["shape"] = grid["shape"][-1:]+grid["shape"][:-1]
            for j in job["jackets"]:
                j["vertices_m"] = [v[-1:]+v[:-1] for v in j["vertices_m"]]
            r = solid_loop.solve(**job)
            np.testing.assert_allclose(r["history_K"],expected["history_K"],rtol=0,atol=1.e-9)
            self.assertAlmostEqual(r["bodies"]["base"]["contacts"][0]["area_m2"],.92e-4)
