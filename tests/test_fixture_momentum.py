import unittest

import numpy as np

from benchmarks.fixture_dynamic import balance
from benchmarks.fixture_live import study, transient


class Momentum(unittest.TestCase):
    def test_integrated_support_and_damping(self):
        # t in [0,2], momentum 1+t, bilateral force 2+t², shoe force t.
        a = dict(momentum_Ns=1., supports_N=2., supports_rate_N_s=0., shoe_N=0.)
        b = dict(momentum_Ns=3., supports_N=6., supports_rate_N_s=4., shoe_N=2.)
        row = balance(a, b, 2., .5, dict(lower_Ns=1.9, upper_Ns=2.1))
        self.assertAlmostEqual(row["endpoint_residual_Ns"], -6.)
        self.assertAlmostEqual(row["support_impulse_Ns"], 4+8/3)
        np.testing.assert_allclose(row["interpolated_residual_Ns"], [-8/3-2.1, -8/3-1.9])

    def test_dynamic_balances(self):
        run = study("P1", trilinear=True, include_temperature=True, depth=0, reverse_z=True)
        data = transient(run, 2, 6.e-6, density=2700., alpha_per_s=1.e5, beta_s=1.e-8,
                         impulse_depth=5)
        for row in data["history"][1:]:
            self.assertLess(abs(row["balance"]["endpoint_residual_Ns"]), 1.e-15)
            low, high = row["balance"]["interpolated_residual_Ns"]
            self.assertLess(low, high)
