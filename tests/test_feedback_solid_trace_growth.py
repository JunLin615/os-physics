import unittest

import numpy as np

from benchmarks.feedback_solid_modes import growth
from benchmarks.feedback_solid_trace_growth import rates, search, trace_basis


class TraceGrowth(unittest.TestCase):
    def test_trace_annihilation(self):
        R = np.random.default_rng(42).normal(size=(2, 3, 12))
        active = np.array([2, 7])
        basis = trace_basis(active, R)
        residual = np.eye(12)-basis @ basis.T
        np.testing.assert_allclose(residual[active], 0., atol=1e-14)
        np.testing.assert_allclose(R @ residual, 0., atol=1e-14)

    def test_compare_all_columns(self):
        result = search(4, 2, 3, 3.4777366, [13., 13.8])
        report = rates(result, (.0001,))
        self.assertEqual(len(report["candidates"]), 2)
        self.assertLess(report["directions"], report["free"])
        for row in report["candidates"]:
            state = result["candidates"][row["candidate"]]
            direct = growth(dict(result, **state), (.0001,))["rates"][0]
            trace = row["rates"][0]
            self.assertAlmostEqual(trace["real_per_s"], direct["real_per_s"], delta=.001)
            self.assertLess(trace["direct_residual_W_K"], 1e-8)
        with self.assertRaisesRegex(ValueError, "support"):
            rates(dict(result, active_nodes=[]))
