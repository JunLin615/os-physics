import unittest

from benchmarks.fin_drift import compare


class FinDrift(unittest.TestCase):
    def test_rod_and_lead_refinement(self):
        for m in (25,200):
            coarse = compare(150,m)
            self.assertEqual(coarse["generating"],[])
            self.assertGreater(coarse["max_window_difference_K"],1e-5)
            fine = compare(1200,m)
            self.assertEqual(fine["generating"][0]["midpoint"],"witness")
            self.assertEqual(fine["no_drift"],[])
            self.assertLess(fine["ac_quadrature_change_K"],1e-14)
            # The ratio fit can adjust the unknown drive even when a fixed
            # drive would miss a window by more than the observation radius.
            self.assertEqual(fine["max_window_difference_K"]>1e-6,m==25)

    def test_incompatible_runs(self):
        row = compare(4800,800,(.75,-.75))
        self.assertLess(row["max_window_difference_K"],2e-8)
        for trial in row["separate"]:
            self.assertEqual(trial[0]["midpoint"],"witness")
        self.assertEqual(row["joint"],[])
