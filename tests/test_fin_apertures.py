from fractions import Fraction as F
import unittest

import numpy as np

from benchmarks.fin_apertures import allowance, distance
from benchmarks.fin_causal import C, M, RHO
from benchmarks.fin_held_cover import compare


class Apertures(unittest.TestCase):
    def test_common(self):
        p = dict(near=[[1,2],[2,1]],far=[[.5,4],[1,4],[2,2]])
        row = allowance(p,12,1.)
        self.assertEqual(row["near_units_K"],0)
        self.assertIsNone(row["curvature_K_m2"])

    def test_uniform_and_crossing(self):
        self.assertEqual(distance([[1,1]], [[2,3]]),1)
        # Equal total weight. Difference CDF has slopes ±1/4,
        # crosses zero inside the second bin. Check by quadrature.
        from scipy.integrate import quad
        value = distance([[1,2],[3,0],[4,2]],[[4,1]])
        def cdf(x):
            return (min(x,1)+max(x-3,0))/2-x/4
        self.assertAlmostEqual(value,quad(lambda x: 2*x*abs(cdf(x)),0,4,points=[1,2,3])[0])
        self.assertEqual(distance([[1,1]], [[.5,1.1],[1,.9]]),F(1,40))

    def test_quadratic_limit(self):
        # A quadratic field attains the second-derivative transport
        # bound for nested uniform spans. k and h vary independently.
        p = dict(near=[[1,1]],far=[[2,1]],local_speed_K_s=1.,local_excess_K=6.)
        price = allowance(p,12.,1.1)
        curvature = (RHO*C+6*15*M**2*1.1)/12
        x,w = np.polynomial.legendre.leggauss(5)
        def mean(radius):
            r = x*radius*1e-3
            return w @ (3+5*r+.5*curvature*r*r)/2
        self.assertAlmostEqual(price["near_units_K"],mean(2)-mean(1))

    def test_clock(self):
        x = np.zeros(4)
        run = (np.array([0.,.2,.4,.6]),x,x)
        mark = dict(end_s=.6, checks_s=[[.6,.6,.6]])
        checks = dict(kind="clock_checks", source="synthetic", scale=[1,1], rate=0,
                      runs=dict(first=mark,second=mark))
        p = dict(near=[[1,1]],far=[[.5,1.1],[1,.9]],local_speed_K_s=1.,local_excess_K=6.)
        result = compare([run,run],checks,98000,1,100,5000,(1.,1.),2,p)
        cost = allowance(p,12,1.)["near_units_K"]
        self.assertAlmostEqual(result["far_K"],1.05*cost+.1131e-6)

    def test_invalid(self):
        for rows in [[], [[5,1]], [[1,-1]], [[1,1],[1,2]], [[1,0]], [[True,1]]]:
            with self.assertRaises(ValueError):
                distance(rows,[[1,1]])
        with self.assertRaises(ValueError):
            allowance(dict(near=[[1,1]],far=[[2,1]]),12,1)


class MeanBound(unittest.TestCase):
    def test_tail_constant(self):
        from scipy.integrate import quad
        def g(x):
            return abs(2*x-3)*np.sqrt(x)*np.exp(-x)
        first,second = (3-np.sqrt(6))/2,(3+np.sqrt(6))/2
        self.assertLess(g(first),1)
        self.assertLess(max(g(1),g(second)),.4)
        area = 1+.8+quad(g,3,np.inf)[0]
        self.assertLess(area*2/np.sqrt(np.pi),2.63)

    def test_frequency_response(self):
        from benchmarks.fin_apertures import spatial_price
        spatial = dict(distance_mm2="1/40",near_radius_mm=1.,combined_radius_mm=1.)
        # Uniform near and candidate far density. Compare the exact
        # harmonic solution, allowing each near location its own phase.
        x,w = np.polynomial.legendre.leggauss(32)
        for d in [5.,7.,9.]:
            for omega in [.01,1,20,100]:
                q = np.sqrt((.1+1j*omega)/4)
                def field(z):
                    return np.exp(-q*z)+np.exp(-q*(284-z))
                def average(radius):
                    return w @ field(d+x*radius)/2
                near = w @ abs(field(x))/2
                difference = abs(.2*(average(.5)-average(1.)))
                self.assertLess(difference,near*spatial_price(spatial,d/1000))

    def test_projection(self):
        run = (np.arange(5)/5,np.arange(5)*.1,np.zeros(5))
        mark = dict(end_s=.8, checks_s=[])
        checks = dict(kind="clock_checks",source="synthetic",scale=[1,1],rate=0,
                      runs=dict(first=mark,second=mark))
        spec = dict(near=[[1,1]],far=[[.5,1.1],[1,.9]],minimum_near_K=-.5)
        row = compare([run,run],checks,98000,1,100,5000,(1.,1.),2,spec)
        self.assertEqual(row["spatial_allowance"]["distance_mm2"],"1/40")
        expected = .4+.5+.103+.8e-5+2.2*1.00001+1
        self.assertAlmostEqual(row["spatial_allowance"]["amplitude_K"][0],expected)
        for changes in [dict(near=[[2.5,1]]),dict(minimum_near_K=1)]:
            with self.assertRaises(ValueError):
                compare([run,run],checks,98000,1,100,5000,(1.,1.),2,dict(spec,**changes))


class Offset(unittest.TestCase):
    def test_translation(self):
        from benchmarks.fin_apertures import centred_profile, spatial_price
        p = centred_profile([[1,1]], [[-.7,.3,2],[.3,1.3,2]])
        self.assertEqual(F(p["shift_mm"]),F(3,10))
        self.assertEqual(p["curvature_bins_mm_mm2"],[])
        self.assertEqual(spatial_price(dict(p,near_radius_mm=1),.006),0)

    def test_quadratic(self):
        from benchmarks.fin_apertures import centred_profile
        p = centred_profile([[1,1]], [[-1,3,1]])
        # 1/2 of the difference of central second moments.
        self.assertEqual(sum(F(w) for x,w in p["curvature_bins_mm_mm2"]),F(1,2))

    def test_complex_temperature(self):
        from benchmarks.fin_apertures import centred_profile, spatial_price
        bins = [[-1,0,1.1],[0,1,.9]]
        p = dict(centred_profile([[1,1]], bins), near_radius_mm=1.)
        self.assertEqual(F(p["shift_mm"]),F(-1,20))
        x,w = np.polynomial.legendre.leggauss(32)
        for d in [5.,7.,9.]:
            for omega in [.01,1,20,100]:
                q = np.sqrt((.1+1j*omega)/4)
                def field(z):
                    return np.exp(-q*z)+np.exp(-q*(284-z))
                near = w @ abs(field(x))/2
                approx = w @ field(d-.05+x)/2
                actual = sum(h*(w @ field(d+(l+r+x*(r-l))/2))/4 for l,r,h in bins)
                self.assertLess(abs(actual-approx), near*spatial_price(p,(d-.05)/1000))

    def test_transfer(self):
        run = (np.arange(5)/5,np.arange(5)*.1,np.zeros(5))
        mark = dict(end_s=.8, checks_s=[])
        checks = dict(kind="clock_checks",source="synthetic",scale=[1,1],rate=0,
                      runs=dict(first=mark,second=mark))
        spec = dict(near=[[1,1]],far_bins=[[-1,0,1.1],[0,1,.9]],minimum_near_K=-.5)
        row = compare([run,run],checks,98000,1,100,5000,(1.,1.),2,spec)
        self.assertAlmostEqual(row["rows"][0]["effective_mm"][0],4.95*np.sqrt(15/18))
        self.assertAlmostEqual(row["rows"][-1]["effective_mm"][1],8.95*np.sqrt(15/12))
        for invalid in [[], [[0,1]], [[1,0,1]], [[0,1,0]], [[0,2,1],[1,3,1]], [[-4,-3,1]]]:
            with self.assertRaises(ValueError):
                compare([run,run],checks,98000,1,100,5000,(1.,1.),2,dict(spec,far_bins=invalid))
