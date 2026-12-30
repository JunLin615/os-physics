import unittest

import numpy as np

from benchmarks.feedback_solid_box_transfer import solve_starts
from benchmarks.feedback_solid_multistart import starts, study
from benchmarks.feedback_solid_parity import full_kernel
from benchmarks.feedback_solid import absorb


class PrismStarts(unittest.TestCase):
    def test_symmetry(self):
        a, b = starts(6, 1, 27, 315., 329.)
        np.testing.assert_array_equal(a, b.T)
        np.testing.assert_array_equal(b, a[::-1, ::-1])
        self.assertGreater(abs(a-b).max(), 1.)
        bad = solve_starts(1, 32, 4., [np.array([[310., 310.], [310., 311.]])])
        self.assertIn("unresolved", bad["trials"][0])

    def test_verify_pair_directly(self):
        out = study(2, count=12)
        G = full_kernel(2, 256)
        pair = [s for s in out["candidates"] if s["inversion_K"] > .5]
        self.assertEqual(len(pair), 2)
        for s in pair:
            other, = s["inversion_matches"]
            T = np.array(s["temperature_K"])
            np.testing.assert_allclose(out["candidates"][other]["temperature_K"], T[::-1],
                                       atol=1e-6, rtol=0)
            q = absorb(np.full(len(T), 3.95), np.zeros_like(T), T)
            self.assertLess(abs(T-300.-G @ q).max(), 1e-8)
        self.assertEqual(len(out["trials"]), 24)
