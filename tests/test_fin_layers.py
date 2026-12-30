from itertools import product
import unittest

import numpy as np

from benchmarks.fin_layers import bound, edge, excess, layers
from benchmarks.fin_memory import centred_slew, cover


class Layers(unittest.TestCase):
    def test_single_interval(self):
        for h in [0., .25, 1., 1.75, 2., 2.2]:
            length = max(0.,1-h/2)
            # Symmetric tent at unit speed, centred subinterval.
            area = (2*length-length**2)/4
            self.assertAlmostEqual(excess(np.ones(1), h), 4*area-h*length)

    def test_tent_integration(self):
        w = np.array([.3, .1, .4])
        profile = layers(w)
        for ratios in product([.2,.5,.8], repeat=3):
            # Independently integrate all triangular departures and
            # rectangular kernel windows on a grid containing the apices.
            t = np.arange(81)/100
            y = np.zeros_like(t)
            start = 0.
            for width, r in zip(w, ratios):
                stop = start+width
                y = np.maximum(y, 2*np.minimum((1-r)*(t-start), r*(stop-t)))
                start = stop
            integral = np.r_[0., np.cumsum((y[1:]+y[:-1])*.005)]
            for h in [0., .2, .25, .39, .61, 1.]:
                z = 4*integral-h*t
                self.assertLessEqual(max(z-np.minimum.accumulate(z)), excess(w,h)+1e-13)
            for i in [2,8,15,32,60]:
                self.assertLessEqual(max(integral[i:]-integral[:-i]),
                                     bound(profile,1.,i/100,1.)+1e-13)

    def test_edge(self):
        # Prefix length a chosen to give the optimum at this h.
        a = .8
        h = 8*(a-a*a/2)*(1-a)
        exact = 4*(a-a*a/2)**2-h*a
        self.assertTrue(exact <= edge(1., h) <= exact+.5/32**2)

    def test_alternating_gaps(self):
        gaps = np.tile([.16,.24], 100)
        profile = layers(gaps)
        self.assertLess(bound(profile,1,.5,.03), .9*centred_slew(gaps,1,.5,.03))
        self.assertEqual(bound(profile,0,.5,.03), 0.)
        with self.assertRaises(ValueError):
            layers([1.,0.])
        with self.assertRaises(ValueError):
            cover([None,None], layer_tents=True)

    def test_signed_lag(self):
        # Each sign of a kernel derivative integrates over a different
        # interval. Check actual convolution of an asymmetric sawtooth.
        from scipy.integrate import quad
        from benchmarks.fin_memory import kernel_slope

        t = np.array([0., .1, .4, .6, .9, 1.])
        d, alpha, gamma = .002, 4e-6, .01
        peak = 6**1.5*np.exp(-1.5)*alpha/(d*d*np.sqrt(4*np.pi))
        slope = kernel_slope(alpha,d,gamma)
        price = bound(layers(np.diff(t)), 1., 2*peak, 2*slope)
        apex = .35
        for end in [1., 1.2, 2.]:
            value = 0.
            for left,right in zip(t,t[1:]):
                def f(x):
                    age = end-x
                    y = 2*min((1-apex)*(x-left),apex*(right-x))
                    kernel = d*np.exp(-gamma*age-d*d/(4*alpha*age))/np.sqrt(4*np.pi*alpha*age**3)
                    return y*kernel*(d*d/(4*alpha*age**2)-1.5/age-gamma)
                value += quad(f,left,right,points=[left+apex*(right-left)])[0]
            self.assertLess(abs(value), price)
