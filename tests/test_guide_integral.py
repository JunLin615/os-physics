from fractions import Fraction as Q
import unittest

from benchmarks.guide_path_integral import check
from os_physics.guide_integral import integrate, attribute_impulse


class PathIntegral(unittest.TestCase):
    def test_curved_integral(self):
        # t^2 from t=0 to 1, impulse density 3+6t², constant signed moments.
        states = [([[1]], [3+6*Q(i,3)**2,-1,2], 0,0) for i in range(4)]
        data = integrate(1,1,[0,1],3,states,time_curvature=[1])
        self.assertEqual(data["impulse_N_s"],((5,5),(5,5)))
        self.assertEqual(data["offset_m"][0],((-Q(1,5),)*2,)*2)
        self.assertEqual(data["offset_m"][1],((Q(2,5),)*2,)*2)

    def test_crossing(self):
        # One pixel switches, with q/K=t² and h=1-t². Integral 2/15.
        states = [([[-1]], [0,0,0], 0,0), ([[1]], [1,0,0],0,0)]
        data = integrate(1,1,[0,1],1,states,time_curvature=[1],bits=80)
        self.assertEqual(data["sign_crossings"],1)
        self.assertIsNone(data["offset_m"])
        self.assertEqual(data["impulse_N_s"][0],(0,0))
        lo,hi = data["impulse_N_s"][1]
        self.assertLess((lo-Q(1,3))**2,Q(2,15))
        self.assertGreater((hi-Q(1,3))**2,Q(2,15))
        self.assertEqual(hi-lo,Q(1,2**80))

    def test_signed_ratios(self):
        # Force radius 1. Moment radius 1/sqrt(12).
        row = ([[0]],[3,-.5,.1],2,2)
        data = integrate(1,1,[0,1],1,[row,row],bits=36)
        self.assertEqual(data["impulse_N_s"],((2,2),(4,4)))
        r = 1/12**.5
        for interval,expected in zip(data["offset_m"],
                                     (((-.5-r)/2,(-.5+r)/4),((.1-r)/2,(.1+r)/2))):
            for (a,b),v in zip(interval,expected):
                self.assertLess(a,v)
                self.assertGreater(b,v)

    def test_path_replay(self):
        out = check()
        for endpoint in out["impulse_N_s"]:
            self.assertLess(endpoint["reference_width"],1e-35)
            self.assertLess(max(map(abs,endpoint["delta"])),1e-14)

    def test_invalid(self):
        row = ([[1]],[1,0,0],0,0)
        for states in ([row],[row]*3,[row,([[1,2]],[1,2,3],0,0)]):
            with self.assertRaises(ValueError):
                integrate(1,1,[0,1],1,states)

    def test_radius_terms(self):
        def capture(r,v):
            row = ([[0]],[3,0,0],r,v)
            return integrate(1,1,[0,1],1,[row,row])
        a,b = capture(4,0),capture(8,8)
        change = attribute_impulse(a,b)
        self.assertEqual(change["center_N_s"],0)
        terms = change["radius_terms_N_s"]
        self.assertEqual(terms["compliance"],(Q(1,3),)*2)
        self.assertEqual(terms["variance"],(Q(2,3),)*2)
        self.assertEqual(terms["switch"],(0,0))
        self.assertEqual(attribute_impulse(b,a)["radius_terms_N_s"]["variance"],(-Q(2,3),)*2)
        zero = capture(0,0)
        self.assertEqual(attribute_impulse(zero,zero)["radius_terms_N_s"]["switch"],(0,0))
