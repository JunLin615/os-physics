import unittest

import numpy as np

from benchmarks.feedback_solid_reseed import compare, remap


class PrismReseed(unittest.TestCase):
    def test_non_nested_transfer(self):
        T = np.array([[300., 302.], [304., 306.]])
        np.testing.assert_allclose(remap(T, 3), [[300, 301, 302], [302, 303, 304], [304, 305, 306]])
        for m in (2, 5, 8):
            self.assertAlmostEqual(remap(T, m).mean(), T.mean())
            np.testing.assert_allclose(remap(T[::-1, ::-1], m), remap(T, m)[::-1, ::-1])

    def test_same_power(self):
        rows = compare([2], modes=64)["trials"]
        self.assertTrue(rows)
        for row in rows:
            self.assertGreater(row["difference_K"], .4)
            self.assertLess(row["inverse_difference_K"], 1e-7)
            for state in row["states"]:
                self.assertLess(state["residual_K"], 1e-7)
