import unittest

import numpy as np

from benchmarks.base_probe_patch_gain import minimax


class Minimax(unittest.TestCase):
    def test_opposed_channels(self):
        # Exact best delay 1.5 s gives a 0.5 m absolute discrepancy in both channels.
        clock = np.arange(3.)
        values = np.column_stack((clock, -clock))
        result = minimax(clock, values, [1., -2.], [1., 1.], [.125, .125],
                         np.array([.0625, .0625]), 24)
        for key, expected in [("necessary_m", .3125), ("sufficient_m", .6875)]:
            a, b = result[key]
            self.assertLessEqual(a, expected)
            self.assertGreaterEqual(b, expected)
            self.assertLess(b-a, 2e-7)

    def test_gain_freedom(self):
        x = np.array([0., 1.])
        values = np.ones((2, 2))
        result = minimax(x, values, [1., 2.], [1., 2.], np.zeros(2), np.zeros(2), 20)
        np.testing.assert_allclose(result["necessary_m"], [.5, .5], atol=1e-6)
        self.assertEqual(result["sufficient_m"], result["necessary_m"])
        with self.assertRaises(ValueError):
            minimax(x, values, [1., 2.], [1., 2.], np.zeros(2), np.zeros(2), 0)

    def test_lag_bound_against_exponential(self):
        from benchmarks.base_probe_patch_gain import lag_sensitivity, problem
        from benchmarks.base_sync import _propagate

        meta, square, projection, force, times, decay, tau = problem(1, (.07, .09, .05, .07), (0., 0.))
        windows = np.asarray(meta["windows_s"])+.037

        def means(lag):
            area = _propagate(square, projection, force, times, windows.ravel(), decay,
                              lag, False, integrate=True)
            return (np.diff(area.reshape(windows.shape))/np.diff(windows))[:, 0]

        self.assertTrue(np.all(abs(means(tau+.0002)-means(tau)) <= .0002*lag_sensitivity(1)))
