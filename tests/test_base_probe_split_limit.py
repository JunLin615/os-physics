import unittest

import numpy as np

from benchmarks.base_probe_split_limit import study


class SplitLimit(unittest.TestCase):
    def test_compare_independent_assembly(self):
        row = study(2, angle_deg=45.)
        self.assertEqual(row["isotropic"], "unresolved")
        small, large = row["cases"]
        self.assertLess(abs(small["gap_remainder_Hz"]), abs(large["gap_remainder_Hz"])/1000)
        np.testing.assert_allclose(small["shift_m"], 0., atol=1e-11)

    def test_rotation_and_isolated_mode(self):
        a, b = [study(2, angle_deg=t, moduli=()) for t in (0., 90.)]
        self.assertAlmostEqual(a["slope_Hz_Pa"]/b["slope_Hz_Pa"], 1.)
        self.assertGreater(abs(a["limit_m"][1]-b["limit_m"][1]), 1e-8)
        with self.assertRaises(ValueError):
            study(2, count=9)
