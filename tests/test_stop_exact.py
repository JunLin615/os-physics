from fractions import Fraction as Q
import unittest

from os_physics.stop_exact import project, readout


class ExactFace(unittest.TestCase):
    def test_projection(self):
        tiny = Q(1, 10**40)
        normal = [Q(3,5), Q(4,5), 0]
        self.assertEqual(project([[1,tiny,3]]*6, normal, [Q(3,5)]*6), (tiny*4/5,)*6)
        with self.assertRaises(ValueError):
            project([[0]*3]*6, [2,0,0], [0]*6)

    def test_unsigned_and_signed_integrals(self):
        # Unit right triangle, penetration x^2, arm -y.
        data = readout(Q(1,2), [0,1,0,Q(1,4),Q(1,4),0], 2, [0,0,-1])
        self.assertEqual(data["active_area_m2"], (Q(1,2),)*2)
        self.assertEqual(data["compression_N"], (Q(1,6),)*2)
        self.assertEqual(data["moment_Nm"], (-Q(1,30),)*2)
        self.assertEqual(readout(1,[0]*6,1)["active_area_m2"], (0,0))

    def test_hidden_strip(self):
        # Positive between x=1/8 and 3/8 only. Pressure 1/64-(x-1/4)^2.
        p = [-3,-35,-3,-3,-3,-3]
        # x from 1/8 to 3/8, y in [0,1-x], arm x - 1/4
        ref = dict(active_area_m2=Q(3,16), compression_N=Q(1,512), moment_Nm=-Q(1,122880))
        for depth in range(5):
            row = readout(Q(1,2), p, Q(1,64), [-Q(1,4),Q(3,4),-Q(1,4)], depth=depth)
            for key, value in ref.items():
                lo, hi = row[key]
                self.assertLessEqual(lo, value)
                self.assertGreaterEqual(hi, value)
                if depth >= 3:
                    self.assertEqual(lo, hi)

    def test_invalid_inputs(self):
        for p in ([0]*5, [float("nan")]*6, [False]*6):
            with self.assertRaises(ValueError):
                readout(1,p,1)
