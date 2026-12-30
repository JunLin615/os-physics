import unittest

import numpy as np

from benchmarks.base_probe_arrival_corner import CORNER
from benchmarks.base_probe_arrival_mixed import GATES, YS, ZS, inputs, onset, study


class Mixed(unittest.TestCase):
    def test_causal_separation_and_shared_clock(self):
        self.assertAlmostEqual(onset(73, 56), CORNER)
        self.assertLess(GATES[-2][1]*1e-6, CORNER)
        self.assertGreater(GATES[-1][0]*1e-6, CORNER)
        for y in YS:
            for z in ZS:
                self.assertAlmostEqual(onset(100-y, 100-z), onset(y, z))
                if (y, z) != (73, 56):
                    self.assertLess(GATES[-1][1]*1e-6, onset(y, z))
        probes = inputs(3)["relative_probes"]
        for name, probe in probes.items():
            self.assertEqual(probe["readout"], probes[name[0]+"_73_56"]["readout"])
            np.testing.assert_allclose(probe["windows_s"], np.array(GATES)*1e-6)

    def test_blind_triangle_and_diagonal_crossing(self):
        out = study(4)
        self.assertEqual(out["count"], 4*3*3*3)
        blind, crossing = out["rows"]
        self.assertLess(blind["spatial_weight_l1"], 1e-14)
        np.testing.assert_allclose(blind["contrast_m"], 0., atol=1e-18)
        # Three millimetres of shared range across a 50 mm cell.
        self.assertAlmostEqual(crossing["spatial_weight_l1"], 4*3/50)
        self.assertGreater(np.linalg.norm(crossing["contrast_m"][0]), 1e-12)
        np.testing.assert_allclose(out["first_minus_second_m"],
                                   -np.array(crossing["contrast_m"]), atol=1e-18)
