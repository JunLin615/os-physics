from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.layer_joint import joint, thermal_norm


class JointErrors(unittest.TestCase):
    def test_material_volume(self):
        left = Q(3*70000000000, 10**16)/Q(54, 100)
        right = Q(12*35000000000, 10**16)/Q(38, 100)
        self.assertEqual(thermal_norm(0), left+right)
        self.assertEqual(thermal_norm(-1000), (9*left+11*right)/10)
        self.assertGreater(thermal_norm(-1000), thermal_norm(1000))

    def test_joint_hull(self):
        data = np.full((2, 8, 4), Q())
        data[:, 0] = [Q(-4), Q(1), Q(4), Q(1)]
        data[1, 1, 3] = Q(10)
        self.assertEqual(joint(data, 0, 0)["limits_Pa"], [-7200000, -4320000])
        report = joint(data, 1000, 10)
        a, b = map(Q, report["limits_Pa"])
        self.assertEqual(a+b, -8*1440000)
        delta = (b+4320000)*100/1440000
        self.assertGreaterEqual(delta**2, 4*thermal_norm(-1000))
        self.assertAlmostEqual(float(delta**2), float(4*thermal_norm(-1000)), 12)
        for u, e in [(-1, 0), (3334, 0), (1, -1)]:
            with self.assertRaises(ValueError):
                joint(data, u, e)
