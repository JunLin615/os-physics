from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from benchmarks.fin_holdout import fit, modes, network, steady, training


class FinHoldout(unittest.TestCase):
    def test_synthetic_recovery_and_guard(self):
        p = [.1, 40., 10.]
        t = np.array([0., .21, 1., 3., 15., 60., 600.])
        field = network(t, p)
        np.testing.assert_allclose(field[:, :3], modes(t, p), atol=2.e-10)
        fitted, _ = fit(t, field[:, :3])
        np.testing.assert_allclose(fitted, p, rtol=1.e-7)
        with self.assertRaises(ValueError):
            fit(t, field)
        with TemporaryDirectory() as d:
            f = Path(d)/"50ss1.csv"
            f.write_bytes(b"wrong input")
            with self.assertRaisesRegex(ValueError, "unmodified"):
                training(f)

    def test_steady_and_time(self):
        p = [.1, 40., 10.]
        coarse, fine = [np.max(abs(network(None, p, n)[0]-steady(p))) for n in (150, 300)]
        self.assertLess(fine, .26*coarse)
        t = np.array([0., 1., 2.])
        exact = network(t, p)
        a, b = [np.max(abs(network(t, p, steps=s)-exact)) for s in (1, 2)]
        self.assertLess(b, a)
