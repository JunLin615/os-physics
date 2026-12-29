import unittest

import numpy as np

from benchmarks.pad_datum import study
from benchmarks.pad_bias import infer


class MotionDatum(unittest.TestCase):
    def test_invariance(self):
        ignored, free, motion, force, both = study()
        self.assertAlmostEqual(ignored["error_N"], 12e-9*3.5e8/.6)
        self.assertLess(ignored["chi_square"], 1e-16)
        self.assertEqual(free["rank"], 4)
        self.assertIn("unresolved", free)
        for r in (motion, force, both):
            self.assertAlmostEqual(r["error_N"], 0.)
            self.assertAlmostEqual(r["estimates"]["datum_m"], 12e-9, places=15)
            self.assertAlmostEqual(r["estimates"]["zero_N"], 12.)
            keys = r["covariance_order"]
            v = np.zeros(len(keys))
            v[keys.index("true_N")] = v[keys.index("zero_N")] = 1.
            self.assertAlmostEqual(v @ r["covariance"] @ v, r["local_std"]["indicated_N"]**2)
        self.assertAlmostEqual(motion["local_std"]["true_N"]**2,
                               ignored["local_std"]["true_N"]**2+(2e-9*3.5e8/.6)**2)
        self.assertLess(both["local_std"]["true_N"], motion["local_std"]["true_N"])

    def test_invalid_anchor(self):
        with self.assertRaises(ValueError):
            infer([], [], reference_m=(0.,1e-9))
        with self.assertRaises(ValueError):
            infer([], [], fit_datum=True, tare_N=(1.,0.))
