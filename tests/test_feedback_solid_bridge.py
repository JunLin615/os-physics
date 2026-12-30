import unittest

import numpy as np

from benchmarks.feedback_solid_bridge import compare, full_kernel


class Blend(unittest.TestCase):
    def test_nested_balance(self):
        p = np.kron(np.eye(4), np.ones((2, 1)))
        lift = np.kron(p, p)
        np.testing.assert_allclose(lift.T @ full_kernel(4, 64) @ lift/4, full_kernel(2, 64),
                                   atol=2e-13)
        with self.assertRaises(ValueError):
            compare(3)

    def test_identity_and_budget(self):
        rows = compare(2, steps=10, ds=.2)["trials"]
        self.assertEqual(len(rows), 4)
        for row in rows:
            self.assertIn("temperature_K", row)
            self.assertEqual(row["trace"][-1]["blend"], 1.)
            self.assertAlmostEqual(row["trace"][0]["incident_W"], row["trace"][-1]["incident_W"])
        self.assertEqual(compare(4, steps=1)["trials"][0]["unresolved"], "step budget")

    def test_return(self):
        rows = compare()["trials"]
        self.assertEqual(len(rows), 4)
        for row in rows:
            self.assertIn("coarse boundary", row["unresolved"])
            trace = row["trace"]
            self.assertTrue(.52 < max(t["blend"] for t in trace) < .53)
            self.assertEqual(trace[-1]["blend"], 0.)
            self.assertLess(trace[-1]["blend_rate"], 0.)
            self.assertGreater(abs(trace[-1]["incident_W"]-trace[0]["incident_W"]), .45)
            self.assertLess(max(t["residual"] for t in trace), 1e-8)
