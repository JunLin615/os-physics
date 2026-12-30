import unittest

import numpy as np

from benchmarks.panel_cross import compare


class CrossSlope(unittest.TestCase):
    def test_mirror_and_direct(self):
        out = compare(2, 2, True, check=True)
        for cap in ("consistent", "lumped"):
            for key in ("low", "high", "center"):
                row = out[key][cap]
                np.testing.assert_allclose(row["slope_rad"], row["direct_rad"], atol=1e-18, rtol=0.)
            np.testing.assert_allclose(out["center"][cap]["slope_rad"], 0., atol=1e-18)
            np.testing.assert_allclose(out["even_rad"][cap], 0., atol=1e-18)
            self.assertAlmostEqual(out["low"][cap]["switch_K"], out["high"][cap]["switch_K"])
            self.assertGreater(min(out["odd_rad"][cap]), 1e-9)
