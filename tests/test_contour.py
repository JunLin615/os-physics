import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Contour(unittest.TestCase):
    def setUp(self):
        source = Path(__file__).resolve().parents[1]/"examples/view_factors.json"
        self.box = dict(json.loads(source.read_text()), method="contour")

    def test_rectangle(self):
        # Offset convolution of two unit squares separated by 0.63 m.
        h = .63
        x, w = np.polynomial.legendre.leggauss(48)
        r = (x+1)/2
        exact = h**2*(w*(1-r)) @ ((h*h+r[:,None]**2+r**2)**-2) @ (w*(1-r))/np.pi
        for scale in (.001, 1, 100):
            points = np.array(self.box["vertices_m"])*[1,1,h]
            report = solve(dict(self.box, vertices_m=(points*scale+3).tolist()))
            self.assertAlmostEqual(report["raw_view_factors"][0][1], exact, places=11)
            self.assertLess(report["max_closure_error"],1e-11)
            self.assertAlmostEqual(report["view_factors"][0][2], (1-exact)/4, places=11)

    def test_self_and_symmetry(self):
        tetra = dict(self.box, vertices_m=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],
                     triangles=[[2,1,0],[2,3,1],[1,3,0],[3,2,0]], patch=list(range(4)))
        np.testing.assert_allclose(solve(tetra)["view_factors"], (1-np.eye(4))/3, atol=1e-12)
        tetra["patch"] = [0,0,1,1]
        self.assertAlmostEqual(solve(tetra)["view_factors"][0][0],1/3)

    def test_reentrant(self):
        self.box["vertices_m"][0] = [.25]*3
        with self.assertRaisesRegex(ValueError,"convex"):
            solve(self.box)
