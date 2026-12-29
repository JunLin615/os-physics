import unittest
from benchmarks.convection_reference import report, series


class Reference(unittest.TestCase):
    def test_series(self):
        self.assertAlmostEqual(series(20), series(40), places=8)
        self.assertEqual(round(series(40), 2), 18.25)

    def test_three_dimensional(self):
        coarse, fine = report(1), report(4)
        self.assertGreater(abs(coarse["minus_series_K"]), 4)
        self.assertLess(abs(fine["minus_series_K"]), .25)
        self.assertLess(abs(fine["balance_W"]), 1e-7)
        self.assertGreater(fine["spread_K"], .04)
