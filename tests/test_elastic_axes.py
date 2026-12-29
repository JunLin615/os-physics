import json
from pathlib import Path
import unittest

import numpy as np
from os_physics import solve


def example(name):
    return json.loads((Path(__file__).resolve().parents[1]/"examples"/(name+".json")).read_text())


class ElasticAxes(unittest.TestCase):
    def test_restraint(self):
        c = example("elastic_axes")
        for order in (1,2):
            r = solve(dict(c,order=order))
            np.testing.assert_allclose(r["stress_Pa"],[[-9.84e6,-8.16e6,-3e6,-2.88e6,0,0]])
        c["fixed"] = [0,1,2,4,5,8]
        np.testing.assert_allclose(solve(c)["stress_Pa"],0,atol=1e-7)

    def test_general(self):
        c = example("elastic_axes")
        # Fully coupled local law, all six independent 3D strain components.
        R = np.array([[1,2,2],[2,1,-2],[-2,2,-1]])/3
        A = np.arange(36).reshape(6,6)/100
        D = (np.eye(6)+A.T @ A)*1e10
        grad = 1e-5*np.array([[3,-2,6],[1,5,-4],[-2,7,-3]])
        c.update(fixed=[],delta_K=None,
                 prescribed_m=list(enumerate((np.array(c["nodes_m"]) @ grad.T).ravel().tolist())))
        c["materials"] = [dict(elasticity=dict(axes=R.tolist(),stiffness_Pa=D.tolist()))]
        e = R @ ((grad+grad.T)/2) @ R.T
        a,b,d,h,j,k = D @ [e[0,0],e[1,1],e[2,2],2*e[0,1],2*e[1,2],2*e[2,0]]
        S = R.T @ [[a,h,k],[h,b,j],[k,j,d]] @ R
        np.testing.assert_allclose(solve(c)["stress_Pa"][0],S[[0,1,2,0,1,2],[0,1,2,1,2,0]],atol=1e-8)

    def test_reciprocal(self):
        c = example("elastic_axes")
        s = c["materials"][0]["elasticity"]
        s.update(axes=np.eye(3).tolist(),nu=[.2,.1,.05])
        c.update(delta_K=None,fixed=[0,1,2,4,5,8],
                 loads_N=[[-1,-2,-3],[1,0,0],[0,2,0],[0,0,3]])
        # Nodal loads correspond to diagonal stress times V/L.
        a,b,d = np.arange(1,4)*6e4
        expected = np.array([a/120-.2*b/120-.05*d/30,b/60-.2*a/120-.1*d/60,
                             d/30-.05*a/30-.1*b/60])*1e-11
        np.testing.assert_allclose(solve(c)["displacement_m"][1:],np.diag(expected),atol=1e-18)

    def test_modes(self):
        c = example("solid_modes")
        ref = solve(c)
        s = example("elastic_axes")["materials"][0]["elasticity"]
        s.update(E_Pa=[1.2e6]*3,nu=[.25]*3,G_Pa=[480000]*3)
        c["materials"] = [dict(elasticity=s,rho_kg_m3=1200)]
        np.testing.assert_allclose(solve(c)["frequency_Hz"],ref["frequency_Hz"])

    def test_invalid(self):
        c = example("elastic_axes")
        s = c["materials"][0]["elasticity"]
        for kw in (dict(nu=[2,1,1]),dict(G_Pa=[0,1,1]),dict(axes=(-np.eye(3)).tolist())):
            with self.assertRaises(ValueError):
                solve(dict(c,materials=[dict(elasticity=dict(s,**kw))]))
        with self.assertRaises(ValueError):
            solve(dict(c,materials=[dict(elasticity=s,E_Pa=1,nu=0)]))
