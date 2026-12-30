from fractions import Fraction as Q
import unittest

import mpmath as mp

from os_physics.pulse_reference import mode_reference, pair_reference


class ModeReference(unittest.TestCase):
    def setUp(self):
        self.data = dict(capacity_J_K=[[2,1,0],[1,3,1],[0,1,2]],
                         conductance_W_K=[[1,-1,0],[-1,2,-1],[0,-1,1]],
                         initial_rise_K=[0,1,1],duration_s=1,
                         offsets_s=[.5,.5],impulses_J=[[1,0,0],[0,0,1]],
                         support_s=[[0,1],[0,1]],max_rate_per_s=[2,2])

    def test_chain(self):
        storage = mode_reference(**self.data,weights=[1]*3)
        self.assertEqual(storage["end_J"]["outward"],(10,10))
        self.assertEqual(storage["integral_J_s"]["outward"],(9,9))
        mode = mode_reference(**self.data,weights=[1,0,-1],shared=True)
        self.assertEqual(mode["rate_per_s"],Q(1,2))
        with mp.workdps(100):
            for row,x in ((mode["end_J"],-2*mp.exp(-.5)),
                          (mode["integral_J_s"],-4*(1-mp.exp(-.5)))):
                self.assertEqual(row["minimum"],row["maximum"])
                lo,hi = row["minimum"]
                self.assertLessEqual(mp.mpf(lo.numerator)/lo.denominator,x)
                self.assertGreaterEqual(mp.mpf(hi.numerator)/hi.denominator,x)
        separate = mode_reference(**self.data,weights=[1,0,-1])
        self.assertLess(separate["end_J"]["outward"][0],mode["end_J"]["outward"][0])

    def test_pair(self):
        for shared in (False,True):
            args = (1,[.25,.75],[[.125,0],[0,.375]],[[0,.5],[.5,1]],[4,4])
            pair = pair_reference(.002,.004,.002,*args,shared=shared)
            def read(a):
                return mode_reference([[.002,0],[0,.002]],[[.006,-.002],[-.002,.006]],
                                      [0,0],*args,weights=a,shared=shared)
            self.assertEqual(read([1,1])["end_J"],pair["stored_J"])
            for key,field in (("end_J","end_difference_K"),("integral_J_s","integral_difference_K_s")):
                for op in ("minimum","maximum"):
                    self.assertEqual(read([1,-1])[key][op],
                                     tuple(Q(.002)*x for x in pair[field][op]))

    def test_not_closed(self):
        for weights in ([1,0,-1+2**-53],[0,0,0],[1,1]):
            with self.assertRaises(ValueError):
                mode_reference(**self.data,weights=weights)
        self.data["conductance_W_K"][0][2] = 1e-30
        with self.assertRaisesRegex(ValueError,"exact"):
            mode_reference(**self.data,weights=[1]*3)
