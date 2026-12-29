import json
from pathlib import Path
from unittest import TestCase
import numpy as np
from os_physics import solve


class Solid(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/solid.json").read_text())

    def test_thermal(self):
        r = solve(self.case)
        np.testing.assert_allclose(r["displacement_m"], np.array(self.case["nodes_m"])*2e-4, atol=1e-18)
        np.testing.assert_allclose(r["stress_Pa"], 0, atol=1e-7)
        r = solve(dict(self.case, fixed=list(range(12))))
        np.testing.assert_allclose(r["stress_Pa"], [[-28e6]*3+[0]*3])

    def test_oblique_patch(self):
        # Apply a known uniform stress tensor on every exterior face.
        x = np.array([[0,0,0],[2,0,0],[1,2,0],[.2,.5,1],[.8,.6,.25]])
        cells = [[0,1,2,4],[0,1,3,4],[0,2,3,4],[1,2,3,4]]
        S = np.array([[2,3,4],[3,5,6],[4,6,7]])*1e6
        tractions = []
        for cell in cells:
            a,b,c = x[cell[:3]]
            normal = np.cross(b-a,c-a)
            normal *= np.sign(normal @ (a-x[4]))
            tractions.append([cell[:3],(S @ normal / np.linalg.norm(normal)).tolist()])
        r = solve(dict(self.case, nodes_m=x.tolist(), tetrahedra=cells, material_ids=[0]*4,
                       delta_K=None, tractions=tractions))
        np.testing.assert_allclose(r["stress_Pa"], [[2e6,5e6,7e6,3e6,6e6,4e6]]*4)
        self.assertLess(r["residual_N"],1e-7)

    def test_bad_mesh(self):
        with self.assertRaises(ValueError):
            solve(dict(self.case, fixed=[]))
        with self.assertRaises(ValueError):
            solve(dict(self.case, tetrahedra=[[0,0,1,2]]))

    def test_quadratic_gradient(self):
        from benchmarks.gradient import gradient
        result = gradient(2, order=2)
        self.assertLess(result["stress_rms_Pa"], 1e-5)
        self.assertLess(result["nodal_rms_error_m"], 1e-16)

    def test_quadratic_reactions(self):
        self.case["materials"][0]["rho_kg_m3"] = 2000
        r = solve(dict(self.case, fixed=list(range(12)), order=2,
                       gravity_m_s2=[0,0,-10], tractions=[[[0,1,2],[2e4,0,0]]]))
        net = np.sum(r["reaction_N"], axis=0) + np.sum(r["mid_reaction_N"], axis=0)
        np.testing.assert_allclose(net, [-1,0,2e4*1e-6/6], atol=1e-10)
        np.testing.assert_allclose(r["stress_Pa"], [[-28e6]*3+[0]*3])
