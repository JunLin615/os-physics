import unittest

import numpy as np

from benchmarks.base_probe_dual import affine_lag, study


class AffineLag(unittest.TestCase):
    def test_ramp_analytic(self):
        for ratio in (.01, 1., 10.):
            end, area = affine_lag(ratio, 1.) @ [0., ratio, 0.]
            self.assertAlmostEqual(end, ratio+np.expm1(-ratio))
            self.assertAlmostEqual(area, ratio/2-end/ratio)

    def test_refinement(self):
        a, b = [study(1, 2, steps=i) for i in (2, 8)]
        for row in (a, b):
            expected = np.array(row["correction_m"])+row["enriched_lag_shift_m"]-np.array(row["trial_lag_shift_m"])
            np.testing.assert_allclose(row["affine_correction_m"], expected, atol=1e-17)
        self.assertTrue(np.all(np.abs(b["enriched_lag_shift_m"]) < np.abs(a["enriched_lag_shift_m"])/10))
