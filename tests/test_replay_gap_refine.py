import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.replay_gap_refine import audit, refine


class Residual(unittest.TestCase):
    def test_exact_accumulator(self):
        # Float-only updates lose the correction to 1/3 after rounding.
        operator = csr_matrix([[3.]])
        result, history = refine(operator, np.array([1.]), lambda x: x/3, 2)
        self.assertEqual(result[0], 1/3)
        self.assertEqual(history[0], 2**-54)
        self.assertLess(history[-1], 1.e-45)

    def test_native_control(self):
        row = audit(steps=0)
        self.assertEqual(row["before"], row["after_rounding"])
        trial = audit(steps=1)
        self.assertEqual(trial["before"], row["before"])
        self.assertLess(trial["residual_inf_N"][1], row["residual_inf_N"][0]*1.e-6)
        with self.assertRaises(ValueError):
            audit(steps=-1)
