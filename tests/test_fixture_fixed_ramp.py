import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_fixed_ramp import balance, check, sources
from benchmarks.fixture_increment import contact_return


class FixedRamp(unittest.TestCase):
    def test_independent_scalar_balance(self):
        # M=2, bilateral spring 5 at gap 2, stop 7 at gap 1.
        unit = csr_matrix([[1.]])
        support = unit, np.array([5.]), np.array([2.])
        old = 3*unit, 4*unit, np.array([17.])
        new = 8*unit, 2*unit, np.array([20.])
        left = np.array([[0.], [2.], [3.]])
        right = np.array([[3.], [1.], [-1.]])
        a = balance(2*unit, old, left, support, (unit, 0*unit, 1.))
        b = balance(2*unit, new, right, support, (unit, 7*unit, 1.))
        self.assertEqual(a[0], 6+8-17-10)
        self.assertEqual(b[0], -2+2+24-20+5+14)
        stop = contact_return(unit, left[0]-1, 0*unit, 7*unit)
        loads = sources(old, new, left, stop)
        self.assertEqual({k: v[0] for k, v in loads.items()},
                         dict(thermal=3., elastic=0., damping=4., contact=7.))
        self.assertEqual((b-a)[0], -8-2+20*3-sum(loads.values())[0])
        reverse = sources(new, old, right, contact_return(unit, right[0]-1, 7*unit, 0*unit))
        self.assertEqual((a-b)[0], 8+4-8*3-sum(reverse.values())[0])

    def test_input_and_failure(self):
        for args in (dict(steps=0), dict(delta_K=np.inf), dict(dynamic_N=-1.)):
            with self.assertRaises(ValueError):
                check(**args)
        with patch("benchmarks.fixture_fixed_ramp.prepare", return_value=dict(unresolved="root")):
            self.assertEqual(check()["unresolved"], "root")
