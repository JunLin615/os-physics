import unittest

import numpy as np
from scipy.optimize import linprog

from benchmarks.shoe_partner_adjoint import support, terminal
from benchmarks.shoe_partner_variable import compare
import test_partner_temperature as fixtures


class TerminalHeat(unittest.TestCase):
    def test_zero_sum(self):
        r = np.array([1., 2., 3., 4.])
        for v in (np.array([1., 2., 3., 4.]), np.array([-1., 2., 2., -1.])):
            result = linprog(-v, A_eq=np.ones((1, 4)), b_eq=[0.], bounds=list(zip(-r, r)))
            self.assertTrue(result.success)
            self.assertAlmostEqual(support(v, r), -result.fun)
            self.assertEqual(support(v, r), support(v+1., r))
        self.assertEqual(support(np.ones(4), r), 0.)

    def test_forward_reverse(self):
        fixtures.PressureHeating.setUpClass()
        rows = fixtures.PressureHeating.rows
        ref = compare(rows, 3)["cases"]["both"]
        r = terminal(rows, 3)
        np.testing.assert_allclose(r["base_K"], ref["shoe_K"]+ref["platen_K"], atol=1e-15, rtol=0.)
        self.assertTrue(np.all(np.array(r["radius_K"]) <= np.array(r["independent_radius_K"])+1e-18))
        shoe_only = terminal(rows, 2, share=1.)
        self.assertEqual(max(shoe_only["radius_K"]), 0.)
