from fractions import Fraction as Q
import unittest

import mpmath as mp

from benchmarks.beam_bounds import classify
from os_physics.pulse_reference import scalar_pulse, outward_range, _decay


def number(q):
    return mp.mpf(q.numerator)/q.denominator


class ScalarPulse(unittest.TestCase):
    def test_direct_quadrature(self):
        with mp.workdps(100):
            for k in (0,Q(1,2**40),3,2000):
                w = scalar_pulse(2,k,3,1,[0,1],Q(3,8),2)
                self.assertEqual(w["edges"]["windows_s"],((0,Q(3,8)),(Q(7,8),1)))
                for r in w.values():
                    spans = r["windows_s"]
                    self.assertEqual(sum(2*(v-u) for u,v in spans),1)
                    self.assertEqual(sum(v*v-u*u for u,v in spans),Q(3,8))
                    rate = number(Q(k)/2)
                    for field, kernel in (
                        ("end_K",lambda t:3*mp.exp((t-1)*rate)),
                        ("integral_K_s",lambda t:3*(-mp.expm1((t-1)*rate)/rate if rate else 1-t))):
                        val = sum(mp.quad(kernel,[number(u),number(v)]) for u,v in spans)
                        a,b = r[field]
                        self.assertLessEqual(number(a),val)
                        self.assertLessEqual(val,number(b))
                        self.assertEqual(classify(outward_range(w,field),(a,b)),"covered")

    def test_full_support_and_tiny_tail(self):
        w = scalar_pulse(1,1,1,1,[0,1],.5,1)
        self.assertEqual(w["center"],w["edges"])
        self.assertEqual(_decay(Q(0)),(1,1))
        self.assertEqual(_decay(Q(300)),(0,Q(1,2**256)))
        self.assertEqual(classify([0.,1.],(1,2)),"unresolved")
        self.assertEqual(classify([0.,1.],(1+Q(1,2**80),2)),"miss")

    def test_unattainable(self):
        for rate,mean in ((1,.4),(3,1/6),(0,.5)):
            with self.assertRaises(ValueError):
                scalar_pulse(1,1,1,1,[0,1],mean,rate)
