from dataclasses import replace
import unittest

import numpy as np
from numpy.polynomial.legendre import leggauss

from benchmarks.stop_ritz import MODEL
from os_physics._guide_stress import _cells, _pixel_energy, snapshot, space


class PixelEnergy(unittest.TestCase):
    def test_exact_linear_residual_at_large_offset(self):
        count = 32
        skew = 1.e-15
        for p,peak in ((3,0.),(3,1.e-6),(3,-1.e-3),(4,1.e-6)):
            model = replace(MODEL,peak=peak)
            x,scale,remainder = space(p,model)
            trace = np.full((p+1,p+1),0.)
            trace[:2,:2] = peak
            row = snapshot(p,x,scale,remainder,count,skew,0.,0.,np.zeros((3,(p+1)**3)),
                           trace.ravel(),0.,model)
            exact = (model.width*model.ny*skew/count)**2/12
            self.assertAlmostEqual(row[3]/exact,1.,places=12)

    def test_projection_tail(self):
        # Step pressure -1,+1 on two equal halves. Its projection onto
        # degree one is 3x/2 on [-1,1], retaining 3/4 of the energy.
        x,w = leggauss(2)
        variance,tail = _pixel_energy(x,w/2,_cells(x,2),1.)
        q = np.array([[-1.,1.],[-1.,1.]])
        for offset in (0.,1.e12):
            self.assertAlmostEqual(tail(q+offset),.25)
        self.assertEqual(tail(np.ones((2,2))),0.)
        self.assertEqual(variance(np.ones((2,2))),0.)

    def test_independent_piecewise_gauss(self):
        n,m = 6,7
        x,w = leggauss(n)
        avg = _cells(x,m)
        variance,tail = _pixel_energy(x,w/2,avg,2.)
        rng = np.random.default_rng(57)
        fields = rng.normal(size=(2,n,n))
        pressure = rng.normal(size=(2,m,m))
        back = avg.T/(m*w[:,None]/2)
        projected = back @ pressure @ back.T
        means = avg @ fields @ avg.T
        # Direct tensor quadrature with independent power interpolation.
        nodes,weights = leggauss(n+2)
        interp = np.linalg.inv(np.vander(x))
        error = np.zeros(2)
        missed = np.zeros(2)
        for i in range(m):
            a = np.vander((2*i+1+nodes)/m-1,n) @ interp
            for j in range(m):
                b = np.vander((2*j+1+nodes)/m-1,n) @ interp
                diff = a @ fields @ b.T-means[:,i,j,None,None]
                gap = a @ projected @ b.T-pressure[:,i,j,None,None]
                error += weights @ diff**2 @ weights/m**2
                missed += weights @ gap**2 @ weights/m**2
        np.testing.assert_allclose(variance(fields),error,rtol=1e-12)
        np.testing.assert_allclose(tail(pressure),missed,rtol=1e-12)
