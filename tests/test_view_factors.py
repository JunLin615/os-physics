import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.thermal import SIGMA


class Visibility(unittest.TestCase):
    def setUp(self):
        self.box = json.loads((Path(__file__).resolve().parents[1]/"examples/view_factors.json").read_text())

    def test_opposite(self):
        result = solve(self.box)
        f = np.array(result["view_factors"])
        np.testing.assert_allclose(f.sum(axis=1),1,atol=3e-13,rtol=0)
        np.testing.assert_allclose(f,f.T)
        np.testing.assert_array_equal(np.diag(f),0)
        # Independent area integral over projected offsets of two unit squares.
        x,w = np.polynomial.legendre.leggauss(24)
        r = (x+1)/2
        exact = (w*(1-r)) @ ((1+r[:,None]**2+r**2)**-2) @ (w*(1-r))/np.pi
        for i in (0,2,3):
            j = {0:1,2:4,3:5}[i]
            self.assertAlmostEqual(f[i,j],exact,delta=.006)

    def test_inner_shield(self):
        box = self.box
        box["power"] = 9
        box["vertices_m"] += (.25+.5*np.array(box["vertices_m"])).tolist()
        box["triangles"] += (8+np.array(box["triangles"])[:,::-1]).tolist()
        box["patch"] = [0]*12+[1]*12
        # Convex inner cube cannot see itself. All intercepted power must
        # arrive at the outer wall. This requires taking the nearest hit.
        geometry = {k:v for k,v in box.items() if k != "kind"}
        cavity = dict(nodes=[0,1],emissivity=[1,1],source="nested boxes",geometry=geometry)
        result = solve(dict(kind="thermal",power_W=[0,1],fixed_K={"0":300},enclosures=[cavity]))
        audit = result["enclosures"][0]["geometry"]
        np.testing.assert_allclose(audit["view_factors"], [[.75,.25],[1,0]])
        self.assertAlmostEqual(audit["raw_view_factors"][0][1], .25, delta=.02)
        self.assertAlmostEqual(result["temperature_K"][1], (300**4+1/(SIGMA*1.5))**.25)
        self.assertAlmostEqual(result["sink_W"][0],1)
        cavity["area_m2"] = [6,1.5]
        with self.assertRaisesRegex(ValueError,"choose geometry"):
            solve(dict(kind="thermal",power_W=[0,1],fixed_K={"0":300},enclosures=[cavity]))

    def test_invalid(self):
        t = self.box["triangles"]
        for triangles in (t[:-1], [row[::-1] for row in t], [t[0][::-1]]+t[1:]):
            with self.assertRaisesRegex(ValueError, "closed"):
                solve(dict(self.box,triangles=triangles,patch=[0]*len(triangles)))
