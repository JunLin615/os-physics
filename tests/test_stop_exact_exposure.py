from fractions import Fraction as Q
import unittest

from os_physics.stop_exact import exposure, readout


class FaceExposure(unittest.TestCase):
    def test_three_crossings(self):
        # p(t)=(t-1/4)(t-1/2)(t-3/4), gain=2t. Independent primitive.
        out = exposure(1,1,[-Q(3,32)]*6,[Q(3,32)]*6,1,[-1]*3,
                       velocities_m_s=[[Q(11,16)]*6]*2,gain=[0,2],time_depth=2)
        def integral(t):
            return 2*t**5/5-3*t**4/4+11*t**3/24-3*t**2/32
        exact = integral(Q(1))-integral(Q(3,4))+integral(Q(1,2))-integral(Q(1,4))
        self.assertEqual(out["active_area_time_m2_s"], (Q(1,2),)*2)
        self.assertEqual(out["weighted_impulse_N_s"], (exact,)*2)
        self.assertEqual(out["weighted_moment_N_m_s"], (-exact,)*2)

    def test_grazing(self):
        out = exposure(1,2,[-1]*6,[-1]*6,1,velocities_m_s=[[2]*6,[-2]*6],time_depth=1)
        for pair in out.values():
            self.assertEqual(pair,(0,0))

    def test_moving_front(self):
        # x<t active on the unit triangle, integrate first in time.
        # int (1-x)^3/2 dx = 1/8, moment times x is 1/40.
        p = [0,-1,0,-Q(1,2),-Q(1,2),0]
        reference = [Q(1,3), Q(1,8), Q(1,40)]
        prev = [1,1,1]
        for level in range(4):
            out = exposure(Q(1,2),1,p,[1+x for x in p],1,[0,1,0],depth=level,time_depth=level)
            for i, ((lo,hi), exact) in enumerate(zip(out.values(),reference)):
                self.assertLessEqual(lo,exact)
                self.assertGreaterEqual(hi,exact)
                self.assertLess(hi-lo,prev[i])
                prev[i] = hi-lo

    def test_static_trace(self):
        p = [1,2,-3,0,0,-1]
        fixed = readout(2,p,4,[0,1,-1],depth=2)
        out = exposure(2,3,p,p,4,[0,1,-1],gain=[0,4],depth=2)
        for a,b,factor in zip(fixed.values(),out.values(),(3,6,6)):
            self.assertEqual(tuple(factor*x for x in a),b)

    def test_invalid(self):
        for field in (dict(gain=[1,-1]), dict(time_depth=True),dict(velocities_m_s=[[0]*6])):
            with self.assertRaises(ValueError):
                exposure(1,1,[0]*6,[0]*6,1,**field)
