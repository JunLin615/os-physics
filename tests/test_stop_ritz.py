import unittest

import numpy as np

from benchmarks.stop_hidden import setup
from benchmarks.stop_ritz import CONTRACTION, K, W, basis, responses, study


class Ritz(unittest.TestCase):
    def test_trace_extremizer(self):
        p = 3
        x, w = np.polynomial.legendre.leggauss(p+1)
        v = basis(x, p)[0]
        b = np.kron(v, v)*np.sqrt(np.kron(w, w)*W**2/4)[:, None]
        c = b @ responses(p, 0.)[:, 1:] @ b.T
        np.testing.assert_allclose(c, c.T, atol=1e-26)
        # Uniform traction attains the bound. No mode may exceed it.
        self.assertAlmostEqual(.36*K*np.linalg.eigvalsh(c)[-1], CONTRACTION, places=12)

    def test_uniform_history(self):
        _, ref = setup(1)
        for p in (1, 3):
            result = study(p, 5, 2, 0., 0., iterations=8)
            self.assertLessEqual(abs(result["impulse_N_s"]-ref["impulse_N_s"]), result["iteration_error_N_s"])
            np.testing.assert_allclose(result["offset_m"], 0., atol=1.e-15)

    def test_perturbed_history(self):
        approx, reference = [study(3, 8, 12, iterations=n) for n in (6, 48)]
        self.assertLess(abs(reference["impulse_N_s"]-approx["impulse_N_s"]), approx["iteration_error_N_s"])
        for a, b, e in zip(approx["centered_moments_N_m_s"], reference["centered_moments_N_m_s"],
                           approx["iteration_moment_error_N_m_s"]):
            self.assertLess(abs(a-b), e)
        self.assertGreater(reference["offset_m"][1], .00025)
        with self.assertRaises(ValueError):
            study(3, 3)
