import unittest

import numpy as np

from benchmarks.platen_cosine import averages, compare


class Modal(unittest.TestCase):
    def test_gram(self):
        mean, gram = averages(8, .5, 1.)
        np.testing.assert_allclose(mean, np.eye(9)[0], atol=1e-14)
        np.testing.assert_allclose(gram, np.eye(9), atol=1e-14)
        x, w = np.polynomial.legendre.leggauss(24)
        samples = np.cos(np.outer(.37+.1*x, np.pi*np.arange(9)))
        samples[:, 1:] *= np.sqrt(2.)
        np.testing.assert_allclose(averages(8, .37, .2)[1], (samples.T*w/2) @ samples, atol=1e-14)

    def test_uniform(self):
        r = compare(0, gain_N_K=0.)["history"][-1]
        # d(shoe-plate)/dt = 7.2 - 1.1 (shoe-plate).
        self.assertAlmostEqual(r["work_J"], .032)
        self.assertAlmostEqual(r["shoe_K"]-r["end_K"], -7.2/1.1*np.expm1(-.22), places=10)

    def test_energy(self):
        rows = compare(4)["history"]
        self.assertLess(max(abs(r["defect_J"]) for r in rows), 1e-14)
        self.assertGreater(rows[2]["mean_K"], rows[1]["mean_K"])
