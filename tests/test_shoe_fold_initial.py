from fractions import Fraction as F
import unittest

from benchmarks.shoe_fold_initial import classify, study
from benchmarks.shoe_fold_refine import FOLD, defect


class FoldInitial(unittest.TestCase):
    def test_exact_double(self):
        self.assertEqual(classify(FOLD, 300)["warm_K"], [310.])
        dt = float(FOLD-F(1, 10**10))
        threshold = F(classify(dt, 300)["critical_K"])
        for offset, count in ((-1, 0), (0, 1), (1, 2)):
            self.assertEqual(classify(dt, threshold+F(offset, 10**25))["warm_count"], count)

    def test_energy_and_cold_solution(self):
        for dt in (.25, .4, .5, 1.):
            for temp in (299., 300., 304.99):
                out = classify(dt, temp)
                for root in out["warm_K"]:
                    self.assertTrue(305 < root < 320)
                    self.assertAlmostEqual(float(F(defect(dt, root)["residual_J"])),
                                           2*(temp-300), places=10)
                self.assertEqual(out["transient_K"], temp)

    def test_inaccessible_roots(self):
        for rise, count in ((2., 0), (2.1, 2)):
            warm = study(rise, tolerance=.01)
            self.assertTrue(warm["first_warm"])
            self.assertEqual(warm["warm_count"], count)
            self.assertGreater(warm["transient_error_K"], 9.9)
            self.assertLess(abs(study(rise, parts=2, tolerance=.01)["transient_error_K"]), 1e-10)
        with self.assertRaises(ValueError):
            classify(.5, 305.)
