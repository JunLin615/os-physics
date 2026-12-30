import unittest

import numpy as np

from benchmarks.base_probe_staggered import INITIAL, TAU, WINDOWS, evaluate, memory


class Staggered(unittest.TestCase):
    def test_memory_is_continuous_across_unequal_windows(self):
        means = memory(WINDOWS, INITIAL, TAU)
        pooled = np.diff(WINDOWS).ravel() @ means
        expected = TAU*(1-np.exp(-WINDOWS[-1, 1]/TAU))*INITIAL
        np.testing.assert_allclose(pooled, expected, rtol=1e-14)
        np.testing.assert_allclose(memory([[0., 1e-20]], INITIAL, TAU)[0], INITIAL)
        for window in ([[0., 0.]], [[-.1, .2]], [[.1, .09]]):
            with self.assertRaises(ValueError):
                memory(window, INITIAL, TAU)

    def test_filter_propagation_matches_residues(self):
        reduced, full, discrepancy = evaluate(2, 9)
        self.assertLess(discrepancy, 1e-16)
        self.assertGreater(abs(full-reduced).max(), 1e-10)
        self.assertTrue(np.all(np.max(abs(full), axis=0) > 1e-7))
