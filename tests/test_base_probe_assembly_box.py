from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_assembly_box import assembly_box, forms, ideal_quadratic
from benchmarks.base_probe_rest_time import propagate
from benchmarks.base_probe_reversal import patch_system
from benchmarks.base_probe_staggered import CROSS


class AssemblyBox(unittest.TestCase):
    def test_hand_integrals(self):
        system = forms(2)
        block = 4*3*3
        zz = 2*block+1
        k, scale = system["stiffness"]
        m, den = system["mass"]
        # x polynomial 2x/L, and its product with (2z/H-1) for z.
        self.assertEqual(Q(m[0, 0], den), Q(16, 5))
        self.assertEqual(Q(k[0, 0], scale), 288000)
        self.assertEqual(Q(k[0, zz], scale), 192000)
        self.assertEqual(Q(k[zz, zz], scale), 32000+Q(16, 15)*1440480)
        mixed = np.zeros(3*block)
        mixed[[0, zz]] = [1., -.5]
        self.assertEqual(ideal_quadratic(system["stiffness"], mixed),
                         288000-192000+(32000+Q(16, 15)*1440480)/4)
        self.assertEqual(system["loads"][0][1, 2*block], Q(12, 5))
        self.assertEqual(system["read"][0][0, block+3], Q(6, 5))
        self.assertEqual(system["read"][0][1, zz], Q(2, 5))

    def test_extra_and_missing_entries(self):
        system = patch_system(2)
        system["stiffness"][0, 0] = 0.
        system["loads"][0, 0] = -1.
        error = assembly_box(2, system)
        self.assertEqual(error["stiffness"][0, 0], 288000)
        self.assertEqual(error["loads"][0, 0], 1.)
        self.assertLess(error["mass"].max(), 2e-16)
        system["mass"][0, 0] += 1e-6
        with self.assertRaises(ArithmeticError):
            assembly_box(2, system)

    def test_uncertain_read_includes_both_signs(self):
        gate = CROSS.windows[-1:]
        bounds = propagate([4827.], np.eye(1), CROSS.drive[:, :1], np.zeros((1, 1)),
                           gate, read_error=np.ones((1, 1)))
        lo, hi = bounds[0][0]
        self.assertLess(lo, -5e-5)
        self.assertGreater(hi, 5e-5)
