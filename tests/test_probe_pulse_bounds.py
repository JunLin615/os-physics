import unittest

from benchmarks.probe_pulse_bounds import estimate, study
from benchmarks.probe_pulse_images import exposure


class StripBounds(unittest.TestCase):
    def test_distinct_integral(self):
        for tau in (.001, .0025, .0045, .01):
            ref = exposure(.09, .11, tau, order=128)
            for n in (6, 16):
                row = estimate(.09, .11, tau, n)
                radius = row["early_K"]+row["quadrature_K"]+row["images_K"]
                self.assertLess(abs(ref-row["rise_K"]), radius)
                self.assertLess(row["images_K"], 1e-30)

    def test_two_boxes(self):
        result = study()
        self.assertTrue(result["opposite"])
        for row in result["rows"]:
            self.assertLess(row["numerical_K"], 7e-11)
            self.assertLess(row["lag_K"], 5e-8)
            self.assertGreater(row["lag_K"], 4e-8)

    def test_invalid(self):
        for options in (dict(order=0), dict(cutoff=0.), dict(cutoff=.02)):
            with self.assertRaises(ValueError):
                estimate(.09, .11, .0025, **options)
