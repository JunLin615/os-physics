from fractions import Fraction as Q
import unittest

import numpy as np

from os_physics._guide_ritz import Model
from os_physics._guide_stress import snapshot,space
from os_physics.guide_face import face


class GuideFace(unittest.TestCase):
    def test_linear(self):
        for n in (1,2,7):
            means,loads,variance = face(2,3,n,[[4,4],[4,4]],nx=1,ny=0,
                                       axial_shift_m=[1,-2])
            self.assertEqual(means[0][0],4+Q(n-1,2*n))
            self.assertEqual(variance,Q(5,3*n*n))
            factor = 1-Q(1,2*n*n)
            self.assertEqual(loads,(48,2*factor,-4*factor))

    def test_large_offset(self):
        model = Model(.02,.01,7e10,5e12,.6,.8,0.,0.,0.)
        for p,n in ((3,8),(4,32)):
            x,scale,rem = space(p,model)
            end = np.zeros((p+1,p+1))
            end[:2,:2] = 1.e-9
            for skew in (1.e-25,-1.e-25):
                row = snapshot(p,x,scale,rem,n,skew,0.,0.,np.zeros((3,(p+1)**3)),
                               end.ravel(),0.,model)
                _,loads,_ = face(.01,5e12,n,end,nx=.6,ny=.8,skew_m=skew)
                np.testing.assert_allclose(row[1],list(map(float,loads)),rtol=2.e-13)

    def test_mixed(self):
        model = Model(.8,.9,1.,9.,.6,.8,0.,0.,0.,.3,-.5)
        p = 3
        x,scale,rem = space(p,model)
        end = np.random.default_rng(58).normal(size=(p+1,p+1))
        for n in (1,3,10):
            row = snapshot(p,x,scale,rem,n,.1,0.,0.,np.zeros((3,(p+1)**3)),end.ravel(),0.,model)
            means,loads,var = face(.9,9.,n,end,nx=.6,ny=.8,skew_m=.1,
                                   axial_shift_m=[.8*.9*.3,-.8*.9*.5])
            np.testing.assert_allclose(row[0],np.asarray(means,float),atol=2.e-14)
            np.testing.assert_allclose(row[1],np.asarray(loads,float),atol=2.e-14)
            self.assertAlmostEqual(row[3],float(var))

    def test_invalid(self):
        for matrix,n in (([[1]],2),([[0,1],[2,3]],0),([[0,1],[2,np.inf]],3)):
            with self.assertRaises(ValueError):
                face(1,1,n,matrix,nx=1,ny=0)
