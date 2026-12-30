import unittest

import numpy as np

from benchmarks.base_probe_patch_holdout import study
from benchmarks.base_probe_ritz_time import study as timing


class Holdout(unittest.TestCase):
    def test_fixed_gain_and_missing_coverage(self):
        result = study(1, 1, 9, offset=0., delay=0., gain=1.01,
                       shifts=(0., .001, .071), tolerance=.01, digits=30)
        refs = timing(1, offsets=(0., .001), digits=30, per_ms=10)["reference_m"]
        for row, ref in zip(result["rows"][:2], refs, strict=True):
            self.assertEqual(row["status"], "within")
            self.assertEqual(row["ritz_m"], ref)
            np.testing.assert_allclose(row["difference_m"],
                                       np.array(ref, float)*1.01-row["q2_m"], atol=1e-18)
        self.assertIn("unresolved", result["rows"][-1])

    def test_exclusion(self):
        row, = study(1, 1, 9, offset=0., delay=.04, gain=10., shifts=(0.,))["rows"]
        self.assertEqual(row["status"], "excluded")
        self.assertIn("unresolved", study(1, 1, 9, shifts=(.1,)))
        with self.assertRaises(ValueError):
            study(1, 1, 9, digits=10)
