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

    def test_directional_centroid_limit(self):
        from benchmarks.base_probe_wave_cap import _center, _trial

        # Sites 10 mm apart. A 1 mm disk allows at most 60% on the left.
        coordinates = np.array([[-3., -4.], [3., 4.]])
        values = np.array([[[0., 0., 0.]], [[6., 0., 8.]]])
        peak, weights, _, d, u = _trial(values, [Fraction(1, 2)]*2, Fraction(2), 10,
                                        coordinates, 1.)
        self.assertAlmostEqual(peak, 4., places=9)
        self.assertLessEqual(sum(x*x for x in _center(weights, coordinates)), 1)
        combined = np.einsum("vgi,gi->v", values, d)+coordinates @ u-np.linalg.norm(u)
        self.assertAlmostEqual(combined.min(), 4.)
        with self.assertRaises(ValueError):
            study(centroid_mm=0.)

    def test_centroid_replay_guard(self):
        result = study(n=3, cells=1, subdivisions=1, caps=[2.], centroid_mm=1.)
        offsets = list(map(Fraction, result["results"][0]["centroid_offset_mm"]))
        self.assertLessEqual(sum(x*x for x in offsets), 1)
        result["centroid_mm"] = 0.
        with self.assertRaises(ValueError):
            replay(result, 2.)
