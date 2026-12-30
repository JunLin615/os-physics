import unittest

import numpy as np

from benchmarks.base_probe_wave_drag import POINT
from benchmarks.base_probe_wave_locus import minimum, study as point
from benchmarks.base_probe_wave_weights import pair_request, study


class Weights(unittest.TestCase):
    def test_fixed_centroid_linear_reading(self):
        positions = np.array([[-1, -1], [1, -1], [-1, 1], [1, 1], [.2, .1]])
        values = (1+positions[:, 0])[:, None, None]
        lo, hi, w, _ = minimum(values, 1e-9, 12, positions)
        self.assertAlmostEqual(lo, 1.)
        self.assertAlmostEqual(hi, 1.)
        np.testing.assert_allclose(w @ positions, 0., atol=1e-14)
        self.assertLess(minimum(values, 1e-9, 12)[1], 1e-9)
        with self.assertRaises(ValueError):
            minimum(values[1:], 1e-9, 12, positions[1:])

    def test_position_and_distribution(self):
        out = study(6)
        centred, free = out["centred"], out["free"]
        np.testing.assert_allclose(centred["centroid_m"], POINT[1:], atol=1e-14, rtol=0.)
        for row in (centred, free):
            self.assertGreaterEqual(min(row["weights"]), 0.)
            self.assertAlmostEqual(sum(row["weights"]), 1.)
            self.assertTrue(row["resolved"])
        self.assertLessEqual(free["minimum_peak_nm"][0], centred["minimum_peak_nm"][1])
        self.assertLessEqual(free["minimum_peak_nm"][0], point(6)["minimum_peak_nm"][1])
        self.assertEqual(len(pair_request()["relative_probes"]), 6)
