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
