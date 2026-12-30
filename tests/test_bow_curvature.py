import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics._bow_grid import transfer


class CellCurvature(unittest.TestCase):
    def setUp(self):
        q,w = np.polynomial.legendre.leggauss(5)
        x,w = (1+q)/2,np.sqrt(w/2)
        self.sensor = np.einsum("i,j,k->ijk",x*w,w,x**2*w)
        self.size = [2.,3.,4.]
        self.grid = dict(x_m=[0.,.7,2.],y_m=[0.,3.],z_m=[0.,1.,4.],
                         increment_K=np.zeros((3,2,3)))

    def test_quadratic(self):
        x,y,z = np.meshgrid(*[self.grid[k] for k in ("x_m","y_m","z_m")],indexing="ij")
        f = x*x-y*y+z*z+x*z
        limits = np.broadcast_to([[2.,2.],[-2.,-2.],[2.,2.]],(2,1,2,3,2))
        grid = dict(self.grid,increment_K=f,curvature_K_m2=limits)
        out = transfer(grid,self.size,self.sensor,0.,0.,1.)
        # Average of (x²-y²+z²+xz) (x/2) (z/4)² over the physical box.
        expected = 4/4/3-9/2/3/3+16/2/5+8/3/4
        self.assertAlmostEqual(out["increment_rad"],expected,places=13)
        self.assertEqual(out["error_rad"],0.)

    def test_local_envelope(self):
        # Independent tensor quadrature of a nonuniform, one-sided envelope.
        caps = np.arange(12.).reshape(2,1,2,3)
        grid = dict(self.grid,curvature_K_m2=np.stack([caps*0,caps],axis=-1))
        out = transfer(grid,self.size,self.sensor,.2,.3,-1.)["curvature"]
        q,w = np.polynomial.legendre.leggauss(8)
        u,v,t = np.meshgrid(*[(1+q)/2]*3,indexing="ij")
        vol = np.einsum("i,j,k->ijk",w,w,w)/8
        total = shift = 0.
        for i,(x0,dx) in enumerate(((0.,.7),(.7,1.3))):
            for k,(z0,dz) in enumerate(((0.,1.),(1.,3.))):
                a,b,c = caps[i,0,k]
                g = (a*dx**2*u*(1-u)+b*9*v*(1-v)+c*dz**2*t*(1-t))/2
                weight = vol*dx*dz/8
                total += np.sum(weight*g*g)
                shift += np.sum(weight*g*(x0+dx*u)/2*((z0+dz*t)/4)**2)
        self.assertAlmostEqual(out["increment_rad"],shift/2)
        self.assertAlmostEqual(out["envelope_rms_K"],np.sqrt(total))
        self.assertAlmostEqual(out["uncertainty_rms_K"],np.sqrt(total)/2)
        self.assertAlmostEqual(out["remainder_rad"],np.sqrt(total)/2)
        self.assertAlmostEqual(out["center_error_rad"],np.sqrt(total/15)/2)

    def test_narrow_patches(self):
        case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
        case.update(degree=4,patches_m=[.0004,.0002,.0002])
        errors = []
        for n in (1,2):
            knots = np.linspace(0.,.001,n+1).tolist()
            grid = dict(x_m=knots,y_m=knots,z_m=knots,increment_K=np.zeros((n+1,)*3).tolist(),
                        curvature_K_m2=np.broadcast_to([-1e6,1e6],(n,n,n,3,2)).tolist())
            data = solve(dict(case,uncertainty=dict(residual_grid=grid)))["uncertainty"]
            d = data["residual_grid"]["curvature"]["error_rad"]
            self.assertGreater(d,0.)
            errors.append(d)
            np.testing.assert_allclose(np.subtract(data["bow_rad"],data["corner_bow_rad"][0]),[-d,d])
        self.assertAlmostEqual(errors[0]/errors[1],4.)

    def test_zero_and_invalid(self):
        limits = np.zeros((2,1,2,3,2))
        for bound in (limits,limits[...,0],limits+np.array([1.,-1.]),limits+np.inf):
            grid = dict(self.grid,curvature_K_m2=bound)
            if bound is limits:
                out = transfer(grid,self.size,self.sensor,.2,.3,-1.)
                self.assertEqual(out["curvature"]["error_rad"],0.)
            else:
                with self.assertRaises(ValueError):
                    transfer(grid,self.size,self.sensor,.2,.3,-1.)
