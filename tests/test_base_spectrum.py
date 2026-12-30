from importlib.util import find_spec
import unittest

import numpy as np

from benchmarks.base_matrix import real, tensor
from benchmarks.base_spectrum import Elastic, quarter_turn, rotation_error, study


class SpectrumCheck(unittest.TestCase):
    def test_rotation(self):
        action = Elastic(2)
        v = np.random.default_rng(33).normal(size=np.prod(action.shape)).astype(real)
        m = tensor(2)[0]
        np.testing.assert_allclose(action.mass(v), m @ v, atol=1e-15)
        y = quarter_turn(action, v)
        np.testing.assert_allclose(action @ y, quarter_turn(action, action @ v),
                                   atol=1e-8, rtol=1e-12)
        orbit = [v, y]
        for _ in range(2):
            orbit.append(quarter_turn(action, orbit[-1]))
        np.testing.assert_array_equal(quarter_turn(action, orbit[-1]), v)
        self.assertLess(rotation_error(action, np.column_stack(orbit)), 1e-13)
        self.assertGreater(rotation_error(action, v[:, None]), .5)

    @unittest.skipUnless(find_spec("skfem") and np.finfo(real).nmant > 52,
                         "requires scikit-fem and extended precision")
    def test_pair(self):
        with self.assertRaises(ValueError):
            study(1, count=0)
        row = study(1, count=4)
        self.assertAlmostEqual(*row["frequency_Hz"][:2])
        self.assertGreater(row["first_rotated_error"], .99)
        self.assertLess(row["first_pair_rotated_error"], 1e-10)
        self.assertLess(row["tensor_mass_gram_max"], 1e-12)
        self.assertLess(max(row["tensor_relative"]), 1e-10)
        self.assertLess(max(map(abs, row["rayleigh_minus_Hz"])), 1e-10)
