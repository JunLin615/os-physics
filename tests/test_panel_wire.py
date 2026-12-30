import unittest

import numpy as np

from benchmarks.panel_wire import compare, network
from benchmarks.panel_transform import trace


class Lead(unittest.TestCase):
    def test_wire_capacity_and_port(self):
        s = 20+30j
        z = np.sqrt(.002*s/.01)
        exact = .01*z/np.tanh(z)
        errors = []
        for cells in (1, 4, 16):
            M, K, q, b = network(2, 3, cells)
            self.assertAlmostEqual(M.sum(), 1.00405)
            self.assertAlmostEqual(K.sum(), .16)
            self.assertAlmostEqual(q.sum(), 0.)
            Y = (K+s*M).toarray()[b:-1, b:-1]
            Y[0, 0] -= .4+s*.00205
            errors.append(abs(1/np.linalg.inv(Y)[0, 0]-exact))
        self.assertLess(errors[2], errors[1]/10)
        self.assertLess(errors[1], errors[0]/10)

    def test_coupling(self):
        M, K, q, b = network(6, 10, 16)
        s = 10+20j
        result = np.linalg.solve((K+s*M).toarray()[:-1, :-1], q[:-1])[b]/s
        ref = trace(64, distributed=True)(s)
        self.assertLess(abs(result/ref-1), .001)
        self.assertGreater(abs(result/trace(64)(s)-1), .001)

    def test_balance_and_steps(self):
        cold = compare(4, 10, 8, 10, .6)
        self.assertEqual(cold["linear_hot_s"], 0.)
        for phase in cold["phases"]:
            self.assertLess(abs(phase["imbalance_J"]), 1e-13)
            self.assertGreater(phase["wire_bath_J"], 0.)
        self.assertLess(cold["max_step_residual_J"], 1e-13)
        hot = [compare(4, 10, 8, n)["linear_hot_s"] for n in (10, 40, 160)]
        self.assertLess(abs(hot[2]-hot[1]), abs(hot[1]-hot[0])/2)
