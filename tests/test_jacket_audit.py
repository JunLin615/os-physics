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
