from fractions import Fraction
import unittest

import numpy as np

from benchmarks.base_probe_wave_cap import replay, study, trial


class WaveDensity(unittest.TestCase):
    def test_peak_gate_vectors_share_one_density(self):
        # Each gate alone can vanish. A shared mass splits 2:1 so
        # 5*w = 10*(1-w), until the density cap forces w lower.
        values = np.array([[[3., 4., 0.], [0., 0., 0.]],
                           [[0., 0., 0.], [6., 0., 8.]]])
        for cap, expected in [(Fraction(2), 10/3), (Fraction(6, 5), 4.)]:
            peak, weights, _, dual = trial(values, [Fraction(1, 2)]*2, cap, 10)
            self.assertAlmostEqual(peak, expected)
            self.assertEqual(sum(weights), 1)
            self.assertLessEqual(max(weights), cap/2)
            self.assertLessEqual(np.linalg.norm(dual, axis=-1).sum(), 1.+1.e-14)

    def test_area_trial_replays(self):
        result = study(n=3, cells=1, subdivisions=1, caps=[1.])
        actual = replay(result, 1.)
        self.assertLess(actual["max_change_nm"], 1.e-5)
        lo, hi = result["results"][0]["minimum_peak_nm"]
        self.assertLessEqual(lo, actual["peak_nm"]+1.e-5)
        self.assertGreaterEqual(hi, actual["peak_nm"]-1.e-5)
        result["results"][0]["masses"][0] = "2"
        with self.assertRaises(ValueError):
            replay(result, 1.)
