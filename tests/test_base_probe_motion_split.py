import unittest

import numpy as np

from benchmarks.base_probe_dual import study as dual
from benchmarks.base_probe_motion_split import study
from benchmarks.base_probe_ritz_time import study as residues


class MotionSplit(unittest.TestCase):
    def test_independent_residues_and_closure(self):
        row = study(1, 2, 2)
        high = residues(2, offsets=(0.,), digits=32, per_ms=2)
        expected = np.array(high["reference_m"][0], float)
        np.testing.assert_allclose(row["fine"]["reference_m"], expected, atol=1e-16, rtol=0.)
        terms = row["fine_minus_trial"]
        summed = np.sum([terms[k+"_m"] for k in ("reference", "motion", "interpolation", "lag")], axis=0)
        np.testing.assert_allclose(summed, dual(1, 2, 2)["correction_m"], atol=1e-17, rtol=0.)

    def test_each_effect_refines(self):
        a, b = [study(1, 2, s)["fine"] for s in (2, 8)]
        for key in ("motion_m", "interpolation_m", "lag_m"):
            self.assertTrue(np.all(np.abs(b[key]) < np.abs(a[key])/10))
        self.assertLess(b["interpolation_m"][1], 0.)
        self.assertGreater(b["motion_m"][1], 0.)
