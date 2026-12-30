from pathlib import Path
import json
import unittest

import numpy as np
from numpy.polynomial.legendre import leggauss

from os_physics import solve
from os_physics._bow_patches import _depth,_shape,_stress,columns
from os_physics._guide_stress import metric,tensor


class BowPatches(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
        self.case.update(degree=4,patches_m=[.0004,.0002,.0003])

    def test_work(self):
        # Work against u=(x^3 z,0,x^2 y^2 z). Only the third component
        # contributes on top. Homogeneous stress modes do zero work.
        x,w = leggauss(7)
        a,b,c,h,nu = .3,.25,.4,.71,.23
        matrix,tail = columns(x,w/2,h,nu,(a,b,c))
        u,v,z = np.meshgrid((x+1)/2,(x+1)/2,h*(x+1)/2,indexing="ij")
        e = np.zeros((6,len(x)**3))
        e[0] = (3*u**2*z).ravel()
        e[2] = (u**2*v**2).ravel()
        e[4] = ((u**3+2*u*v**2*z)/2).ravel()
        e[5] = (u**2*v*z).ravel()
        scale = np.sqrt(np.outer([1,1,1,2,2,2],h*tensor(w,w,w)/8))
        work = (metric(e,nu,inverse=True)*scale).ravel() @ matrix
        np.testing.assert_allclose(work,[-2*a*h*(.25+c*c/12),0,0,0],atol=1.e-13)
        self.assertGreater(np.linalg.norm(tail),0.)

    def test_energy(self):
        # Direct piecewise integration, y is a normalized box.
        n = 6
        h,nu = .9,.33
        x,w = leggauss(n)
        mat,tail = columns(x,w/2,h,nu,(.25,.25,.5))
        gram = mat.T @ mat + tail.T @ tail
        q,t = leggauss(n+2)
        depth = _depth(q,h,n-2)
        ref = np.zeros_like(gram)
        for i in range(8):
            s = _stress(_shape((i+(1+q)/2)/8,.25,.25),depth)
            weights = h*np.array([1,1,1,2,2,2])[:,None,None]*t[:,None]*t/16
            m = (np.sqrt(weights)[:,:,:,None]*metric(s,nu)).reshape(-1,n-3)
            ref += m.T @ m
        np.testing.assert_allclose(gram,ref,rtol=1.e-11,atol=1.e-12)

    def test_support(self):
        out = solve(dict(self.case,uncertainty=dict(spatial=True,normal_N_m3=[[1.e12,3.e12],[4.e12,6.e12]])))
        lo,hi = out["bow_rad"]
        a,b = out["uncertainty"]["bow_rad"]
        self.assertLessEqual(a,lo)
        self.assertGreaterEqual(b,hi)

    def test_invalid(self):
        for spec in ([.0005,.0001,.001],[.0003,.0001,0.],[0.,.0002,.001]):
            with self.assertRaises(ValueError):
                solve(dict(self.case,patches_m=spec))
