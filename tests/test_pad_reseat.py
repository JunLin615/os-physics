import unittest

from benchmarks.pad_drift import design, layouts
from benchmarks.pad_reseat import bias, compare


class Reseat(unittest.TestCase):
    def test_single_extra_has_no_contrast(self):
        result = compare([(3., 0., .4)])
        self.assertEqual(result["offset_rank"], 2)
        baseline = design(layouts()["loaded"], reference=True, thermometer=True)
        self.assertAlmostEqual(result["original_check_std_N"], baseline["prediction_std"][0])

    def test_information_order(self):
        extra = [(3., 0., .4), (9., 0., .4)]
        free = compare(extra)
        anchored = compare(extra, references=[(0, .002), (1, 1.), (2, 2.)])
        self.assertEqual(free["offset_rank"], 3)
        self.assertAlmostEqual(free["original_check_std_N"], 6.59462, places=4)
        self.assertLess(anchored["original_check_std_N"], 3.)
        fixed = compare(extra, offsets=(0., 0., 0.), references=[(i, 1e-7) for i in range(3)])
        baseline = design(layouts()["angled"], reference=True, thermometer=True)
        self.assertAlmostEqual(fixed["original_check_std_N"], baseline["prediction_std"][0], places=5)

    def test_signed_shift(self):
        extra = [(3., 0., .4), (9., 0., .4)]
        a = bias(extra)
        b = bias(extra, offsets=(-.05, -5., -10.))
        self.assertAlmostEqual(a["predicted_bias_N"], -b["predicted_bias_N"])
        self.assertAlmostEqual(a["linear_chi_square"], b["linear_chi_square"])

    def test_invalid(self):
        with self.assertRaises(ValueError):
            compare([(3., 0., .4)], references=[(2, 0.)])
