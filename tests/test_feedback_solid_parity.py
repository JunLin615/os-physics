import unittest

import numpy as np

from benchmarks.feedback_solid_parity import check, full_kernel, kernel


class PrismParity(unittest.TestCase):
    def test_independent_parity_blocks(self):
        m, modes = 3, 20
        full = full_kernel(m, modes)
        z = np.arange(1., 10.).reshape(m, m)
        for sign in (-1, 1):
            q = np.vstack([sign*z[::-1], z])
            q = np.hstack([q[:, ::-1], q])
            exact = (full @ q.ravel()).reshape(2*m, 2*m)[m:, m:]
            reduced = kernel(m, modes, odd_x=sign == -1)
            np.testing.assert_allclose(reduced @ z.ravel(), exact.ravel(), atol=1e-10)

    def test_inverted_pair(self):
        report = check(2, 64, np.arange(1., 22., .25))
        a, b = next(x["pair"] for x in report["rows"] if "pair" in x)
        self.assertAlmostEqual(a["incident_W"], b["incident_W"], delta=1e-8)
        self.assertGreater(a["inversion_K"], .4)
        self.assertLess(a["diagonal_K"], 1e-7)
        np.testing.assert_allclose(np.array(a["temperature_K"])[::-1, ::-1],
                                   b["temperature_K"], rtol=0., atol=1e-7)
