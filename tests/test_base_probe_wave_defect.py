from fractions import Fraction
import unittest

import numpy as np

from benchmarks.base_probe_wave_defect import multiply, study
from benchmarks.base_probe_wave_direct import direct
from benchmarks.base_probe_wave_locus import tip


class TimeDefect(unittest.TestCase):
    def test_sparse_integer_products(self):
        terms = {(0, 0): Fraction(-3, 5), (0, 1): Fraction(4, 5), (1, 1): Fraction(2, 5)}
        scale, apply = multiply(terms, 2)
        x = np.array([[2**78+7, -2**60], [-2**72-1, 123]], object)
        y = scale*apply(x)
        for i in range(2):
            np.testing.assert_array_equal(y[i], sum(a*x[j] for (k, j), a in terms.items() if k == i))
        with self.assertRaises(ArithmeticError):
            apply(x*2**60)

    def test_two_orders_against_modes(self):
        modal = tip(2, 1, "")[-1]
        for degree in [4, 8]:
            result = study(2, 1, order=degree, step_us=100.)
            actual = direct(2, 1, order=degree, step_us=100.)[0]
            discrepancy = np.linalg.norm(actual-modal, axis=-1).max()*1.e9
            self.assertGreater(discrepancy, 1.e-6)
            self.assertLess(discrepancy, result["vector_nm"])
            self.assertLess(result["vector_nm"], 5. if degree == 4 else .002)

    def test_shifted_gates_and_mirrored_mesh(self):
        result = study(2, 2, "xyz", order=20, step_us=50., edges=[.001, .0011, .002])
        self.assertLess(result["vector_nm"], 1.e-6)
