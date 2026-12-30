import unittest

from benchmarks.shoe_strip_graded import compare


class ThermalClock(unittest.TestCase):
    def test_independent_steps(self):
        def run(steps, theta):
            return compare(False, bins=2, depths=(4,), heat_substeps=steps, theta=theta)

        reference = run(1, 1.)
        implicit = run(3, 1.)
        centered = run(3, .5)
        for r in (reference, implicit, centered):
            self.assertEqual(r["stage_J"], reference["stage_J"])
            case, = r["cases"]
            self.assertLess(abs(case["balance_defect_J"]), 1e-19)
            self.assertGreaterEqual(case["peak_K"], case["exposure_K"])
            self.assertLessEqual(case["min_K"], case["exposure_K"])
        self.assertNotEqual(implicit["cases"][0]["end_K"], centered["cases"][0]["end_K"])

    def test_invalid(self):
        for steps, theta in ((True, .5), (0, .5), (1, -1.), (1, float("nan"))):
            with self.assertRaises(ValueError):
                compare(True, heat_substeps=steps, theta=theta)
